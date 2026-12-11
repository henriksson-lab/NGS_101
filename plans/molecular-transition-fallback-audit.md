# Molecular transition fallback audit

All 839 catalogue protocols have a recorded first pass. Checkpoint 1680
passed Pages build and deployment. The original first 40 entries all
have recorded dispositions. Checkpoint numbers are retained as push labels.
The distinct count is deduplicated across the molecular audit ledgers and
matched against catalogue directories. The earlier count included the shared
TSV header once. The first-pass count includes partial graph and presentation reviews, which retain their open source and modelling work.
A notes-only model is broken as a protocol deliverable until it has a finished schematic. A local fix can count as
a recorded audit pass while that protocol stays broken.

A recorded pass is an audit milestone. The completion target for every
catalogue entry is a finished schematic that passes the ordinary
publication checks, including visible sequence in a reaction step,
or an explicit `disabled` disposition. Review the defining originals
and delegated source materials for missing sequence evidence before
deciding which outcome is supported. Preserve the exact sections and
source blockers. Keep disabled protocols in the repair inventory.
They do not render in the normal site build or count toward protocol
totals. Prioritize existing broken and notes-only entries. A follow-up
publication pass does not increment the distinct-protocol audit count.

### Publication-gate follow-up

#### Connected workflows and reaction conditions

Pause new reader checkoffs while this pass is open. Run
`python3 tools/audit_protocol_presentation.py --site _site --flow --format tsv`
on the assembled public catalogue. Resolve the visible route of each retained
library against its graph materials. Separate independent library routes by
name, and move secondary preparations and unchanged workups to closed support.
Review the condition text in the report alongside captions and nearby prose.
Keep molecular selections and consequential source discrepancies visible.
Repeat the screen after fixes, and record any remaining candidates and why
they require protocol-specific review.

The repair cleared all 38 graph-proven split pairs across 25 pages.
The publication check now rejects every split it can establish from the
displayed graph lineages. Continue screening manually assembled diagrams
and visible conditions before reopening reader review.

The flow report lists the displayed start and endpoint for each graph-derived
route and flags multiple open workflows with missing graph identities.
It also surfaces visible Nextera and Tn5 adapter uncertainties for source
review. A published reagent order, a conditional molecular contact and a
study-specific native junction need separate evidence. Use the existing
source review before assigning the remaining sequence or geometry.

#### Reader feedback and adapter follow-up

The [dated user checkoffs](../catalogue/manual_protocol_reviews.md) record the
manual review standard and outstanding comments. For the next presentation
pass, start with repeated disclosure labels and captions in scRepli-seq,
snu-seq and PIP-seq. Check whether each repetition represents
the same view or a distinct preparation before removing it. Recheck
scMNase-seq and ECCITE-seq after their label cleanup. Trael-seq now shows
the primer contact shared by its test and production aliquots once.

Prioritize these adapter questions on the published pages. These are review
targets. Check the original and the applicability of the named reference
before assigning a study-specific oligo.

| Protocol | Adapter question or next source |
|---|---|
| scMNase-seq | Universal adapter stock. Compare the cited methods and Illumina 1005709. |
| OAK and ReDeeM | PN2000094 stock and contact. Review the cited Chromium guide revision for each preparation. |
| CAGEscan | Adapter-replacement primer placement. Start with corrected Supplementary Table 8. |
| ChIA-Drop | Study stock and junction. Check part numbers against CG00043 Rev A. |
| ChIPmentation | Loaded transposase strands. Separate the stock evidence from the recovered primer orders. |
| ECCITE-seq | Historical transcript Read 2 arm. Compare the supplement and CG000086 Rev K. |
| scDNase-seq | Adapter and index stock. Compare the cited Hu method and Illumina 1000000002694. |
| In situ Hi-C | Study-specific indexed adapter. Check the Rao supplement and cited version. |
| TAPS | Post-PCR arms and index. Check the published kit assignment and its index orders. |
| Nano3P-seq | AMX body beyond the documented attachment interval. Check the historical SQK-DCS109 guide. |
| cfMeDIP-seq | Exact stock and first-copy junction. Compare the E7337AA overview and Set 1 primer table. |
| scNMT-seq | RNA-library Nextera XT stock and junction. Verify the study version and primary kit guide. |
| snHi-C | Historical mouse-library adapter. Locate the study-era sequencing facility procedure. |
| R2C2 | Human RAD004 and historical SIRV 1D attachments. Keep the two preparations separate. |

The [publication repair ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-publication-repairs.tsv)
records twenty first audit passes for protocols outside the earlier ledgers.

The rendered restoration checks passed for ACE-seq, ChRO-seq, and CLiPPR-seq.
Pairing lint found zero problematic duplexes across the three pages.
ACE-seq shows the Swift manual's Set A P5 arm with study kit revision open.
ChRO-seq shows the common Kwak PRO-seq VRA3 adapter for the Jurkat route,
with the study assignment inferred and the 5′ choice open. CLiPPR-seq shows
the NEB bead-bound dT25 capture interval. Its cited RNase R method was checked,
and the exact Collibri kit revision and index remain open.

Review CAP-seq and PLAC-seq in parallel after the site build identified
both as lacking visible sequence in a reaction step. For CAP-seq, trace
the Solexa preparation and its applicability to the affinity-selected
library. For PLAC-seq, check the original ligation and library-preparation
references for a sequence or local junction that can be shown at the
reaction where it is used. Record each source disposition before any
public-read analysis. Recheck pairing and the site publication gate for
any restored schematic.

CAP-seq's cited Skene supplement supports end preparation and reaction
order. Its two local checks and pairing lint passed. The visible-sequence
gate still fails, so CAP-seq is disabled pending historical Illumina
adapter and primer evidence. PLAC-seq's Data S1 supports the filled and
joined MboI ends, and the original Rao procedure supplies the library
preparation stages. PLAC-seq builds and passes the sequence gate and
pairing lint. The study's exact Illumina oligo assignments remain open.

Next, review GRO-seq and yeast eccDNA Circle-seq in parallel. For GRO-seq,
trace the historical Illumina small-RNA kit and verify which adapter
families apply to the study's 5′-first route. For Circle-seq, inspect the
Apollo 324 and REPLI-g procedure sources for evidence that applies to
the sequenced library. Keep validation-only primers out of its library
workflow. Both pages currently fail the sequence gate.

The local pages now pass the sequence gate and pairing lint. GRO-seq's
historical Illumina guide and comparison experiment support an inferred
5′ adapter assignment. Its exact kit revision, 3′ adapter, and primer
assignments remain open. Yeast eccDNA Circle-seq's defining Methods and
NotI product sheet support the depicted depletion reaction and cohesive
ends. The Apollo 324 kit revision and library oligos remain open.

The next parallel checks cover Start-seq and scRRBS. Trace cited
RNA-library preparation for Start-seq and check the restriction and
library-preparation chemistry for scRRBS. The build omitted both for
lack of visible sequence. Any restoration must place sequence in the
reaction supported by the source.

Start-seq now shows a source-qualified inferred 5′ linker in the
standard branch and preserves the 3′-first order. The original
supplement and custom-branch oligos remain open. scRRBS now shows
the reported MspI and Klenow reactions for representative mouse
and lambda duplexes. Both pages pass their local checks, pairing
lint, and the sequence gate.

Next, review cfMeDIP-seq and ChEC-seq. Both still fail the visible-sequence
gate. For cfMeDIP-seq, verify the adapter-ligated input and the library
preparation used for the selected route. For ChEC-seq, check the selected
study's fragmentation and library-preparation originals before assigning
an oligo or junction to a reaction.

The fresh site build accepted both repairs at the sequence gate.
cfMeDIP-seq shows the named non-methylated NEBNext adapter option and
the independently prepared filler, with the published filler length
discrepancy disclosed. ChEC-seq shows an inferred local TruSeq stem
and ligation junction based on its cited multiplex workflow. Both
retain study-specific oligo and index limits in their source reviews.

Next, review FragSeq and HydraPsiSeq. Both were omitted by the last
completed build. Check the original library-preparation sources
for an oligo or sequence-bearing reaction applicable to the selected
route, and verify any restoration with the visible-sequence gate
and pairing lint.

HydraPsiSeq's defining Figure 1 supplies the yeast 18S rRNA interval
now shown through cleavage and end repair. Its local checks, sequence
gate, and pairing lint pass. The current NEB manual documents the kit
family, and the historical SKU, revision, and exact oligos remain open.

FragSeq now shows the PCR-primer family from the recovered ABI kit
guide and discloses where it differs from the study's computational
filters. Its local checks, pairing lint, and sequence gate passed.
Exact ligation oligos, study barcode assignments, and SOLiD cycles
remain open.

The next parallel reviews cover ARM-seq and Hydro-tRNAseq. Check the
study-specific library preparation and cited originals for applicable
sequence evidence, and verify any restoration against the gate.

Hydro-tRNAseq now shows both adapter ligations based on the directly
cited Hafner method. The study assignment is inferred, and the exact
barcode and acquired read geometry remain open. The page passed all
16 local checks, pairing lint, and the sequence gate. ARM-seq also passes
the gate with inferred 3′ adapter and RT-primer bodies. The exact 2015 kit,
5′ adapter, and indexing assignments remain open. Next, review the
original irCLIP adapter and library procedure and check the AlkaAniline-seq
library sources for sequence evidence that applies to the selected route.

irCLIP now shows the sealed labelled adapter junction and discloses
the different conjugation times reported in the Methods and supplementary
figure. All 50 local checks, pairing lint, and the sequence gate passed.
This was a follow-up to an earlier audit.

AlkAniline-seq now passes the gate by showing the inferred NEBNext
3′ adapter and RT-primer landing before the selective N+1 ligation.
The defining supplement and exact 5′, PCR, and index assignments
remain open. This is a follow-up to an existing audit.

The next parallel checks cover FASTGRO and DRIPc-seq. Trace the
library-preparation citations and kit identities for the selected
RNA routes before assigning any adapter or primer sequence.

FASTGRO passes the gate after adding regional adapter junctions for
the NEBNext kits named in the published Key Resources Table. Historical
adapter member, index, and acquired read geometry remain open.
DRIPc-seq passes the gate after adding the sourced RT primer classes
and restoring the upstream elution step. The adapter and PCR identities
remain open. Bulk human KAS-seq passes after adding the inferred
P5-side arm shared by the Swift kit options. The historical kit
revision, indexing stock, and PCR sites remain open.

The next parallel checks cover LiGR-seq and DNBSEQ library circularization.
For LiGR-seq, trace the native RNA library preparation. For DNBSEQ,
check the vendor originals for sequence applicable to the selected
strand and junction.

LiGR-seq passes the gate after adding an inferred SMARTer universal
forward PCR primer and its carried amplicon sequence. The switch
oligo, index, and first-cycle binding remain open. The DNBSEQ
follow-up passes with a representative UDB strand that carries
the published regional motifs through closure and repeat synthesis.
Exact strand selection and splint geometry remain open. Next, check
the original library-preparation sources for scNOMe-seq and GAM.

scNOMe-seq now shows the published GM_3 indexing primers at the
LibraryAmp precursor. GAM's regional TruSeq HT library uses the
published F5C2 index pair. NicE-seq shows the reported nick geometry
on a representative duplex. ChIRP-seq was re-enabled for the selected
HeLa route after historical Illumina originals supported the inferred
PCR primer assignment. All four passed local page and sequence checks.
The next parallel reviews check the source-defined Duplex Repair
reactions for human cfDNA and the cited library preparation for
disabled ChOR-seq.

The 180-protocol checkpoint was pushed as `8f7afa09` and passed
[GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47153109825).
The local build completed with 415 listed protocols. ChOR-seq is
included, and disabled Duplex Repair and DAMAGE-seq are excluded.
The [next audit ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-180.tsv)
starts with DRIP-seq and the original yeast CUT&RUN workflow. Both
pass the local sequence gate while their exact library assignments
remain open. The next parallel checks cover DART-seq's human RNA
library preparation and the human PicoPlex DNA-seq kit workflow.

Both pass the gate. DART-seq shows the inferred NEBNext junction
and USER opening, and PicoPLEX shows the published A1 index pair
with inferred strand placement. The next local repairs also passed:
Fiber-seq's regional SMRTbell primer target, scID-seq's source-linked
Actin reporter and PCR1, RAMDA-seq's Nextera XT mosaic end, and
Ovation RNA-Seq V2's regional poly(dT) priming. The ledger records
their remaining kit and study assignments. The active parallel reviews
covered POINT and ORGANIC profiling. Both passed local verification
after adding source-qualified adapter intervals. Human PTA passes
with inferred P5/P7 windows, and the separately labelled 2013
oxBS-seq reference passes with its published control duplex. The
original 2012 oxRRBS library remains open. Next, check the relevant
library-preparation sources for CHEM-seq and PIP-seq.

CHEM-seq now passes with a supported inferred legacy Solexa adapter
interval. Human PIP-seq passes after expanding the cited Illumina
Small RNA v1.5 ligations, reverse transcription, and PCR. i-BLESS
passes using the published primer-defined ends and retained tags.
The next parallel reviews cover the human DAB-seq library and
mouse STARmap readout. DAb-seq's existing sequence-bearing workflow
now opens by default and passes the gate. The page records the
linked Mission Bio attachment's printed C1 revision alongside its
A1 metadata. The next independent review covers the NEBNext Ultra II
Directional RNA vendor workflow. It now passes with an explicit
E7335 Index 1 worked example. Yeast TeloTag also passes after moving
the published tag into the actual fill-in and sealed-nick states.
The next parallel kit checks cover NEBNext Low Bias Small RNA
and Oxford Nanopore Ultra-Long V14. Both passed local verification,
as did Oxford Nanopore Rapid Sequencing V14. Nick-seq's follow-up
now shows the documented nick and its regional tail priming.
The next parallel checks cover inverse PCR and the sequencing-library
route of Digenome-seq.

The [200-protocol checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-180.tsv)
was pushed as `708b4319`. Its local build included 439 schematics
and passed link checks. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47158645270)
completed successfully.

The [next ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-200.tsv)
starts with the Digenome-seq human sequencing library. The next
parallel source checks covered DiMeLo-seq, CATCH-seq, and GoT-ChA.
Digenome-seq, DiMeLo-seq, and CATCH-seq are present in the link-checked
site build. GoT-ChA, CoLa-seq, scNMT-seq, sciTo-seq, and Telo-seq passed
local sequence checks. RiboMethSeq (Illumina) now shows a regional
3′ adapter ligation. SIMPLE-seq and PAR-CLIP now show their existing
sequence-bearing workflows by default. The 220-protocol checkpoint
ledger records 20 local publication-gate passes. The latest repairs
cover spinDrop, SLAM-seq, PRO-cap, scEND5-seq, TCP-seq, and QuRIE-seq.
Source limitations for the exact library geometry stay in their
individual reviews. The checkpoint was pushed as `19677b3d`.
[GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47161506278)
completed successfully.

The [240-protocol checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-220.tsv)
records 19 local sequence-gate passes and one disabled protocol, TSA-seq.
It was pushed as `09b38512`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47163679939)
failed its catalogue check because the TSA-seq snapshot row still said
`documented`. The snapshot correction was pushed as `a18441a5` after
all 85 catalogue checks passed locally. The
[corrected Pages run](https://github.com/henriksson-lab/NGS_101/actions/runs/47163957078)
completed successfully.

The [260-protocol checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-240.tsv)
records 17 sequence-gate passes and three disabled protocols. The checkpoint
was pushed as `0e80aaf4`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47166559699)
completed successfully. nano-COP also passed a follow-up check after the
source-described C10 tract became visible in adapter assembly. That repeat
review stays outside the distinct-protocol count.

The [next ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-260.tsv)
records 20 more distinct audits. redBS-seq, CPD-seq and SMART-3SEQ
passed the publication build. Incomplete schematics were disabled after
repair and source review attempts, with follow-up sources recorded. The CROPseq-multi follow-up
restores the common primer-derived region on the dial-out PCR product and
remains outside the distinct-protocol count. When promoting a protocol,
verify its finder facets in the index build and explicitly mark values the
model leaves unassigned.

The 280-protocol checkpoint was pushed as `64b6e6de`.
[GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47169606247)
completed successfully.

The [next audit ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-280.tsv)
records new bounded repairs and deferred source checks.

Use a high count of geometry and reaction fallbacks to find private graphs
with several repair opportunities. Start with a relation the original
source can establish. In SCOPE-seq, the physical bead pools could be typed
independently of the unresolved bead oligo and its DNA lookup. In G4RP-seq,
the exact validation primers belonged to RT-qPCR, so their presence in a
diagram did not resolve the sequencing-library sequence. Check that the
visible sequence belongs to the workflow a page claims to document.

The [300-protocol checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-280.tsv)
records 20 more distinct audits. The checkpoint was pushed as `3360b3f3` and passed
[GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47171692629).
Several private drafts gained verified local sequences, while exact final
library assembly or source coverage remains open. On the next pass,
prioritize a complete route where the sources already establish the
input, the products and the sequencing endpoint. For incomplete routes,
record the specific source or missing molecular relation that would
enable a later repair.

The [320-protocol checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-300.tsv)
records 20 protocols absent from the earlier audit ledgers. The checkpoint
was pushed as `af2360a1` and passed
[GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47174134118). The [next ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-320.tsv)
will prioritize published examples where both initial primer footprints
can be computed from the actual molecular inputs. Track repeats in the
follow-up ledger so the checkpoint counts remain distinct. Where exact
primers bind only after an initial single-strand copy, show the incoming
strand, its copy and the second landing. Where the source identifies only
a compatible primer family, label the local binding as conditional.
Do not use the final duplex to stand in for the incoming substrate.

The [340-protocol checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-320.tsv)
was pushed as `b8e1fda3` and passed
[GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47176827751). In the [next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-340.tsv),
prioritize cases where an unavailable geometry hides a reported ligation
junction or primer footprint. Check known local geometry on the precursor
even when the full reaction is unresolved. Retain the source-delegation gate
before using public reads to investigate the remaining gaps.

The [360-protocol checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-340.tsv)
was pushed as `de728e2f` and passed
[GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47179417553). The [next batch ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-360.tsv)
records the source scope, edits and remaining limits.

After checkpoint 360, continue ranking remaining protocols by explicit PCR,
ligation and transition fallbacks. Start with published protocols in which
the reagent order or one binding footprint is already documented, and with
notes-only protocols whose known local geometry can support a visible
reaction. Where a primer recognises only the first copy, verify that copy
before attaching a duplex-level PCR declaration. Where source versions
differ, record which kit or primer family supports each drawn relation.

The [380-protocol checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-360.tsv)
was pushed as `4d47da46` and passed
[GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47182024443). Review the next protocols in the
[post-380 ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-380.tsv).

The next batch will prioritize the remaining published fallbacks whose
precursors already carry source-supported arms, including the first copy
from a circle or a single strand. Keep any spacer, unassigned index, and
different preparation branch explicit. For notes-only protocols, use the
same source checks and add a private preview when a reaction can be drawn
with supported sequence. The visible-sequence gate remains one publication
requirement, alongside the full workflow and source boundaries.

The [400-protocol checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-380.tsv)
was pushed as `2a7f7208` and passed
[GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47184087954). The [next batch ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-400.tsv)
records the subsequent reviews.

After checkpoint 400, prioritize remaining cases that attach fallback PCR
geometry to a completed library or omit a source-known intermediate. Then
take the remaining explicit ligation fallbacks already tied to a matching
kit or source. When evidence supports a local bond or footprint but leaves
the full product unresolved, record what is known and identify the specific
next source or model relation. This also applies to unpublished previews.

Several recent failures came from exact reagent sequences that were already
declared in inventory and disappeared from the reaction product view.
Check the material handed to the next step for retained primer or adapter
regions. A product can carry a supported local sequence while the original
primer landing or the opposite ligation junction remains open. Use the
existing model for those local views. Consider a shared change when the same
verified transition repeatedly cannot represent its actual input and product.

The latest batch found two recurrent ways to recover geometry before taking
on a broader model change. A ligation can show its checked local base pairs
and sealed bonds while the rest of the adapter still needs reconstruction.
Also check which arms remain after cleavage or ligation and carry those
strands into the next PCR. Reserve a primer-site assertion for a footprint
supported on that material. A sequenced internal motif or an equivalent
primer from another kit edition can guide source review but cannot establish
the identity of the ordered PCR stock.

The geometry fallbacks and unresolved reaction steps are emergency remedies for a specific evidence or model boundary. Start with steps that install a junction, strand, handle, or identifier. Prioritize a specific product drawn without its precursor and a local transition for which the current code cites usable sequence or end evidence. Retain a smaller set of source-limited controls to test the distinction.

The [420-protocol checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-400.tsv)
was pushed as `2386da2e`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47186737401)
passed while the [next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-420.tsv) was underway.

The 420–440 batch includes a shared PCR-rendering change for DMS-seq. When
amplification sites are unresolved, preserve a validated closed-circle substrate
in the PCR panel. Include `lib/pcr.py` with that protocol at checkpoint 440.

At the next checkpoint, prioritize the reactions where an exact cited kit
revision and printed oligos can resolve a native landing site. For protocols
with one primer site known on a single-stranded input, check that first copy
and carry its actual product to later PCR. Keep the intact mixture and its
physical recovery explicit when a checked product is representative.

The [440 checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-420.tsv)
was pushed as `343eb3b3`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47189312028)
passed while the [next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-440.tsv) was underway.

The hydro-tRNAseq follow-up in this batch checks the inherited 21-base
forward primer on a representative first strand. Its source review records
the follow-up, and the earlier publication repair already counts toward
distinct coverage. The mim-tRNAseq follow-up likewise checks the second local primer copy on a
previously counted protocol. Include both follow-up file sets when publishing
this batch.

Next, check the active fallbacks that still point to completed libraries,
then work through source-known recovery and ligation steps with incomplete
precursors. Keep a cited commercial guide tied to its exact catalog and
revision, and flag historical applicability when the paper names only the
kit. Carry the original native mixture through shared PCR and cleanup even
when only one product class has a checked footprint.

The [460 checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-440.tsv)
was pushed as `764a797e`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47191771307)
passed while the [next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-460.tsv) was underway.

Continue prioritizing whole-template fallbacks. For heterogeneous precursor
pools, check one source-supported product class and keep its remaining
companion classes explicit. For inaccessible defining sources, record the
actual text or figure retrieved and the unresolved source dependency before
moving to an independent protocol.

The [480 checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-460.tsv)
was pushed as `9e5178b6`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47194773426)
passed while the [next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-480.tsv) was underway.

Include the G4access notes-only evidence summary in catalogue/ours.tsv
when publishing this batch. The row stays at notes status.

For modified or branched precursors, preserve the incoming state in the
fallback and show any verified local primer pairing directly. A footprint
can be checked on a spacer-bearing template while polymerase traversal
and the companion primer remain open. Use a single checked duplex where the source
establishes both occupied ends. Keep local inferred intervals separate
when their linkage on one molecule is still open.

The 500 checkpoint was pushed as `11359b3a`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47197334420) passed while work continued in the [current batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-500.tsv). Review later index PCR separately from the mixed founding reaction. Trace the same co-carried intermediates before assigning independent downstream aliquots.

The 520 checkpoint was pushed as `6ee344ec`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47199494776) passed while the [next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-520.tsv) was underway. Check the existing audit ledgers for prior passes before dispatch and preserve substantive repeat repairs in the follow-up ledger.

The 540 checkpoint was pushed as `634082bb`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47201807263) passed while work continued in the [next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-540.tsv). For transcription-assisted preparations, trace a printed handle through transcription and first-strand copying before claiming a PCR contact. Keep independent amplification regions separate until evidence supports their connection.

The 560 checkpoint was pushed as `4f2a979f`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47204104804) passed while work continued on the [next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-560.tsv). In PCRs that start from one released strand, check which common primer site exists on that strand and which appears only after copying.

## Rolling catalogue audit

Each loop starts with central refinement, followed by a bounded batch,
integration and verification. Use parallel workers for independent
protocols. Keep cross-protocol model or renderer changes with the central
reviewer. A gap that recurs can earn shared work once the existing local
model and rendering paths have been checked.

Start with clear candidates in the first 40 and move through other uses
of unavailable geometry, MAGIC and unresolved molecular handoffs. Then
review the rest of `catalogue/ours.tsv`, using the presentation audit and
input/source inventories to help order entries. Compare slugs with a completed disposition in the round
ledgers against the catalogue between rounds. The baseline has 839 catalogue
entries, including 332 notes-only entries. Include protocols without
fallback hits and record whether a protocol already passes, was fixed,
is source-blocked or is still notes-only. A protocol with multiple flagged
steps gets one count for its first recorded audit and may have follow-ups.
Recheck deferred work when the source or model dependency changes.

After each 20 distinct protocols, commit and push the verified checkpoint,
then identify the associated CI run. Continue the next batch while CI runs.
Inspect completed results on later loops, and address failures caused by
the checkpoint. The audit ends when all catalogue protocols have a recorded
disposition and the supported actions are applied and verified.

## Pilot results

- **smol-seq.** The published primers establish a partial-handle intermediate that carries into round 2. First-copy geometry also checks how the initial single-stranded SRO acquires the Forward MQ site.
- **scCC.** The existing end-geometry model supports the local 3′ T/A join and a derived bond to P7. Reciprocal sealing and the full PCR substrate remain source-qualified limits.
- **HRF-Seq.** A reusable single-strand primer extension verifies the initial landing, preserves symbolic copied regions and identifiers, and derives the strand on which the next primer lands. Multiple checked copies can share the same PCR program.

Source scopes, remaining questions, and verification are recorded in the [pilot ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-pilots.tsv).

## Follow-up batch

This batch tests reuse across four different substrates. Keep the 40-protocol ranking as the intake order for later passes.

| Protocol | Question for this pass | Acceptance |
| --- | --- | --- |
| scDam&T-seq | Can the single-strand copying model follow both cDNA classes without inventing separate reactions? | Check first and subsequent landings per class. Retain the mixed physical preparation and its unresolved companion material. |
| 10x Visium | Can the two strands of the native pre-index fork be checked locally? | Use the selected guide revision to establish both initial primer sites and derive the indexed reference where supported. |
| inDrops-2 | Do the existing ligation primitives cover the printed modified adapter? | Resolve the paired core, local ligating end, and supported product junction. Leave unassigned sealing and template context explicit. |
| sci-CAR-seq | Can the graph show early gap filling and later PCR within one program? | Separate the phases and retain the RNA and ATAC classes in each mixed aliquot. Mark inferred end geometry and check the printed primer arms on a representative filled template. |

Both PCR pilots reused the single-strand copying model. Successive copies now preserve explicit ambiguity complements such as B/V. inDrops-2 used the existing ligation geometry for its local bond. sci-CAR-seq used existing graph steps to show local gap filling and later cycling in one reaction, and now checks both primer placements on a representative filled template for each branch.

The [follow-up ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-followup.tsv) records source checks, changes, and deferred questions.

## Copy and junction batch

G&T-seq reused first-cycle copying with one physical primer. PBA checked the
reporter landing and copied barcode in a bound complex using existing scene
geometry. SaferSeqS and Hybrid BAG-seq checked local bonds with existing
end geometry. SaferSeqS also exposed an inferred nick before the reported seal.

Apply the same criterion to remaining PCR fallbacks. If the printed handles
support opposing landings on one representative molecule, check both with
the insert represented symbolically. Record occupancy and uncertain adapter
interiors separately. Revisit shared bound-complex copying when a second
protocol needs to track the same participating strands through the graph.

Continue with easySHARE-seq, Microbe-seq, SMART-seq3 and sci-Hi-C to check
other gap-filled targets, switched cDNA and an indexed ligation end.
The [copy and junction ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-copy-and-joins.tsv)
records the source scope and deferred questions.

## Template and end batch

Use the smallest source-supported geometry for each reaction. Check both
primer sites on one representative template when possible, and show the
validated first copy when only one site is anchored. For indexed adapters,
inspect the variant family for conserved ligating ends and keep the selected
well example distinct from the invariant.

Describe mixture composition qualitatively when it affects interpretation.
A representative molecule establishes a possible geometry. Where helpful,
give an explicitly theoretical expectation, such as relative classes under
equal and independent Nextera end assignment. Production, ligation,
amplification, and recovery efficiencies can shift the realized mixture.
Keep these expectations optional and exclude product ratios from verification
and tests.

The [template and end ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-template-ends.tsv)
records the checked geometries and remaining source limits. easySHARE-seq
and SMART-seq3 now display the verified paired PCR landings alongside the
first copies. Microbe-seq checks one bead-primer landing on a provisional
preprint-derived model. sci-Hi-C shows the conserved ligating ends of both
indexed families, with A1 as the complete adapter example.

## Joins and first copies batch

Small-seq reuses a single declaration for reactive ends and displayed
products. scSPRITE shows the joined strand for each source-supported tag
overlap and retains a separate Y-even evidence boundary. DBiT-seq and
MARS-seq2.0 use checked first copies, then show paired binding on the
derived duplex. The [joins and first copies ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-joins-and-first-copies.tsv)
records the source scope and deferred questions.

The checked PCR geometry is shown using existing detail views. Before
changing shared rendering, check how the affected callers display primer
geometry and guard against duplicate or oversized diagrams.

MARIO used the same single-strand approach for two RNA ligations and
checked DP5 and DP3 on the BamHI-reopened cDNA and its first copy. It closes
the [first 20-protocol checkpoint](../catalogue/curation_rounds/2026-12-03-molecular-transition-checkpoint-20.tsv).
Continue with SEC-seq, GAGE-seq and EpiDamID to test vendor-linked reagent
evidence and how PCR references are tied to the actual substrate.

## Reagent handoffs batch

SEC-seq and GAGE-seq now show ligation-ready ends and the products that
feed PCR. EpiDamID derives a representative PCR duplex from the stated
cDNA precursor. MPX checks its A and B splinted pixel-template closures;
the separate reporter transfer still needs a trajectory. See the [reagent
handoffs ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-reagent-handoffs.tsv).

## Compound steps batch

MOLseq checks two representative joins with an intervening photocleavage.
MC-4C checks proximity ligation and subsequent circle closure on separate
selected states. CROPseq-multi stages the reactions supported by the
source, with padlock arm and seal coordinates still open. Flex derives
a local copy through AB8 from the checked gel-bead landing; the physical
antibody-oligo attachment remains unresolved. See the [compound steps
ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-compound-steps.tsv).

Next compare Stereo-seq and nano-COP for delegated native handoffs,
and 10x Multiome and ChIL-seq for checked PCR precursors. Record exactly
which architecture or source revision a representative geometry uses.

## Native handoffs batch

Stereo-seq checks both splint arms on a candidate circle while leaving
native MDA initiation open. Nano-COP distinguishes supportive RT and
motor attachment across cleanup, with kit-specific ends still unassigned.
Multiome separates the initial gap-fill hold and pooled PCR, and ChIL-seq
shows the two checked first copies on the selected cDNA. See the [native
handoffs ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-native-handoffs.tsv).

Track the primer-stock boundary as a shared design question. Multiome's
one named stock currently supplies two unresolved priming roles because
the graph models known primer species or symmetric sites. Compare other
source-declared primer pools before changing this contract.

The next eight ranks will close the first 40. Take Seq-Scope, DOGMA-seq,
TEA-seq and Pseudo-seq first. Then take NG Capture-C, MIRACL-seq, POINT and
DNBSEQ library circularization for the 40-protocol checkpoint.

## End boundaries and catalogue expansion

Seq-Scope follows the eluted single strand through two checked first
copies and matched indexing sites. DOGMA-seq and TEA-seq start with the
study's cited kit revision and show the catalog-linked local adapter
junctions. Pseudo-seq shows the RNA ligation roles and preserves both
non-nucleotide spacers in its representative closed cDNA. See the [end
boundaries ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-end-boundaries.tsv).

NG Capture-C narrows the indexing handoff. MIRACL-seq stages the supported
steps of its catalog-linked guide. POINT records a historical kit source
blocker, and DNBSEQ records a regional topology with open splint register. The [checkpoint
ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-checkpoint-40.tsv)
keeps source-limited outcomes visible.

After the ranked 40, use the same source-first triage on fresh fallback hits.
Start with SHARE-seq, MATQ-seq, scDamID and scRRBS. Their flagged steps test
source-known primer arms, single-primer cycling, a finished-library proxy
and an unverified material transfer. Give each source blocker a concrete
next source before moving to the next independent protocol.

## Catalogue audit after the first 40

SHARE-seq and MATQ-seq show checked first copies, scope the paired template
to representative molecules and preserve known identifiers. scDamID uses
the actual precursor even where PCR cannot yet be placed. scRRBS carries
the same molecular state across the transfer between PCR rounds while
retaining uncertainty about transfer and recovery. See the [first
catalogue batch ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-first-pass.tsv).

The [next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-second-pass.tsv)
compares vendor-dependent joins, multiple capture-derived products and
reaction inventory. ChAR-seq shows a local cohesive join with the
complete USER hairpin still unspecified. Slide-tags now shows post-GEM
recovery and local GEX adapter bonds. SMART-seq-total shows both first
copies and one regional indexing landing in its notes-only model.
ECCITE-seq shows checked local reverse-primer landings for antibody tags
and hashtags. Full native cDNA geometry remains open.

The [third catalogue batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-third-pass.tsv)
prioritizes physical transitions that precede an indexed output. 5PSeq
shows a regional barcode-to-RNA bond and separate fragmentation.
snRandom-seq derives a representative preamplification duplex. IRCLIP
shows its checked circle and first-copy primer footprints. ZipSeq now
starts cDNA amplification from the recovered mixed eluate.

Next, inspect scCAT-seq, sci-L3-WGS, Nick-seq and LM-seq to test how
published local sequence and end evidence can resolve native PCR or adapter
fallbacks across other library families.

The [fourth catalogue batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-fourth-pass.tsv)
records the checked local sci-L3-WGS hairpin join and Nick-seq's separate
restriction digests, cleanups and pooling. scCAT-seq checks both initial
PCR footprints and carries recovered material into final PCR. LM-Seq
checks both primer sites on an inferred ligation product.

The [60-protocol checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-checkpoint-60.tsv)
records symmetric or regional priming in scMT-seq, DR-seq and scSNV-seq,
and distinct short-adapter PCR inputs in partial-UDG ancient DNA. Next
inspect CUT&RUN.ChIP, G4-seq, scTrio-seq and nanonome for prior-stage
hand-offs and checked local molecular geometry.

The [fifth catalogue batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-fifth-pass.tsv)
records the local CUT&RUN.ChIP joins, G4-seq same-template reset and
re-priming, scTrio-seq first copies, and separate nanoNOMe end-preparation
phases. The [sixth batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-sixth-pass.tsv)
records two conditional S1-END-seq adapter folds, Holo-Seq library stages,
Rho-seq adapter joins, and the NanoStrand-seq ME/S5 duplex and Tn5 binding.

The [seventh catalogue batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-seventh-pass.tsv)
updates Rend-seq's regional ligation, Duplex Pro-seq's emulsion handling,
HAC-seq's RNA-to-library stages and DAb-seq's actual library-PCR inputs.
The [eighth batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-eighth-pass.tsv)
shows terminal cordycepin in ssDNA-seq permanganate and a representative
dA-tailed MapR fragment. This batch also shows the RNA-to-cDNA path in
APEX-RIP and separates CoRE incision and copying in SISSOR.

The [80-protocol checkpoint ledger](../catalogue/curation_rounds/2026-12-03-molecular-transition-checkpoint-80.tsv)
records checked HyRAD regional end geometry, distinct SLIC-seq adapter
processing phases, NAIL-seq tagging footprints and both scRICA-seq first
copies. Continue with scEDU-seq, scComplete-seq, HybriSeq and DAP-seq. Prioritize
source-supported strand starts, consumed precursors and local adapter ends.

The [ninth catalogue batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-ninth-pass.tsv)
records the scEdU-seq local adapter join, conditional scComplete-seq
reverse footprint, HybriSeq barcode ligation windows and the actual
DAP-seq eluted PCR precursor. The [tenth batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-tenth-pass.tsv)
checks the QTI-seq closure landmarks and routes SMRF-seq PCR from the
recovered conversion product. SAMOSA tracks annealed adapters into
ligation, and MethylSaferSeqS checks the biotin-dU primer footprint.

Next inspect scRepli-seq, D-NAscent, ini-seq and Bubble-seq for
unresolved end geometry or historical reagent handoffs. Start from the named original
preparation instead of importing a matching endpoint from a later kit.

The [eleventh catalogue batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-eleventh-pass.tsv)
checks regional scRepli-seq adapter and primer windows and makes the
source-backed repair, elution and restriction steps explicit in
D-NAscent, ini-seq and Bubble-seq. The [twelfth batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-twelfth-pass.tsv)
starts with the OAK RNA-only primer copies and RELACS opened adapter
arms, keeping each next reaction tied to its actual precursor. It also checks
Time-ChIP elution and SDR-seq emulsion release and cleanup, where the
main improvement is tracking the retained fraction into the next reaction.
PA-m6A-seq and 3P-seq distinguish kit-family ordering from geometry that
can be checked against printed oligos. scCARE-seq checks both indexing
paths on representative duplexes from the mixed preamplification. 3′T-fill
checks the printed cohesive P7 adapter and models one regional bond.

For the next refinement, inspect how the shared workflow renderer exposes
PCR geometry. The scCARE-seq indexing diagrams use the existing annotation
hook because the graph workflow currently displays ligation and extension
geometry but omits PCR pairing views. Check existing page annotations before
making these views automatic to avoid duplicating them. Treat rendering
and support for multiple template references in one physical PCR as
separate changes. Require source-supported first-copy substrates before
replacing the scCARE-seq preamplification fallback.

The [thirteenth batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-thirteenth-pass.tsv)
prioritizes cases where the source establishes an adapter join or paired
core while downstream priming remains ambiguous. The 2OMe-seq and 3′READS
fallbacks now show their actual precursor views. 2b-RAD checks the
ordinary adapter cores and keeps the inverted nucleotide as a separate
chemical claim. Cappable-seq distinguishes the structural cap donor from
the catalyst and follows the decapped RNA through the reaction stop.

The [fourteenth batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-fourteenth-pass.tsv)
checks the boundary between the vendor stock and the physical transfer.
CABaGe carries the intact adapter mix into ligation and separates loading
from molecular conversion. For ac4C-seq, the manuscript supports the
second ligation and a PCR precursor at regional scope. The chemical
workup remains a separate source question. CC-seq puts the universal and
indexed primer roles on the allocated production fraction. CAGEscan ties the
checked first copy and later paired sites to the product that reaches its
final PCR fallback. BID-seq carries all three identifiers into the two
allocated PCR references and shows the representative RNA5 join.


CATS checks both first copies and the inward sites in one PCR, retaining
the conflicting labels in its source notes. The [fifteenth batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-fifteenth-pass.tsv)
starts with 6mACE-seq, where bead elution, proteinase K treatment and
ethanol recovery are separate material handoffs. The original CEL-seq now
shows the RA3 junction and the quench and dilution before RT. The same
batch tracks the bisDRIP-seq aqueous fractions through pooling and the
BOLORAMIS RCA backbone through anchoring. CLAPS-seq checks the local
extension footprint, while the 5hmC SMRTbell model uses its directly
cited genomic construction route to stage the cohesive end geometry.

The [sixteenth batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-sixteenth-pass.tsv)
distinguishes an adapter end with a printed basis from a representative
compatibility model. BL-Hi-C checks both S2 ends on one bridge duplex
using the published oligos. BotSeqS marks both terminal bases of its
checked A:T precursor as inferred. BLISS carries the RA3/RTP complement
through copying into the PCR input. BLESS derives the retained duplex
regions after release and checks both P1/P3 sites before purification.

The [seventeenth batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-seventeenth-pass.tsv)
starts with BisMapR's second-strand mixture. It distinguishes the reported
reaction and retained RNA-derived products from the unresolved kit stock
composition. CAT-ATAC and CAP-seq track the recovered material through
physical preparation and extraction. CapTrap-seq derives its PCR precursor
from the actual template and primer in second-strand extension.

The batch also distinguishes exact end or primer evidence from a
representative ligation model. AlkAniline-seq and Chromium v1 mark the
derived adapter ends as inferred. 4C-seq retains the printed orientation
without assigning native circle landings, and aa-tRNA-seq separates
three ligations with different reagent and allocation boundaries.

The [eighteenth batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-eighteenth-pass.tsv)
checks actual precursor identity across the PCR input boundary. GEM-X 3′ v4
uses a predecessor-qualified primer pair for a conditional first-copy
model. GEM-X 5′ v3 and AIRR 5′-RACE show regional precursors with open
pairing. Abseq tracks the four independent overlap-extension products
until their combined aqueous recovery.

The [nineteenth batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-nineteenth-pass.tsv)
tracks what happens to preparations that retain multiple molecular
classes. ARTR-seq and AP-seq distinguish chemical changes from physical
recovery. Apt-seq carries the separate RNA/cDNA and aptamer DNA
components into one joint PCR. GEM-X 5′ V(D)J v3 checks a representative
ligation end and follows the actual eluate into index PCR.

The [twentieth batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-twentieth-pass.tsv)
starts with the Atrandi sequencing-side ligation. The printed adapter
end supports a local checked junction precursor independently of the
barcode-side sequence and cassette order. BD Rhapsody follows the actual
RPE eluate, PCR allocations and cleanup into indexing. Spatial-ATAC-Hi-C
references the actual bead-bound PCR preparation, and ASAP-seq follows
both retained fractions into tag PCR and checks a representative first copy.

The [twenty-first batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-twenty-first-pass.tsv)
separates PCR roles and material transfers where exact primer sites remain
open. Bind-n-Seq keeps the QC assay separate, SLIC-CAGE distinguishes
carrier and library targets, and CAPP-seq follows each capture-derived
aliquot. AHARIBO stages the named RNA-seq kit at the level supported by
its guide.

The [twenty-second batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-twenty-second-pass.tsv)
starts with the Chem-seq affinity workup. Both JQ1 branches preserve
the physical SDS eluate and residual beads separately. Crosslink
reversal operates on the recovered material. ChAIR and cfMeDIP-seq track
separate PCR precursors, and ChIP-BS-seq exposes both consecutive conversions
before post-conversion PCR diagnostics. CELLO-seq checks conditional first
copies and carries the independent qPCR and production fractions.

The [twenty-third batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-twenty-third-pass.tsv)
starts with the P2-defined copy and lambda-defined P1 window of ChIP-exo
and the recovered barcoded pool of ChIA-Drop. Each confines its ligation
claim to the region supported by the source or explicitly marked inference.
ChIPmentation separates ReadyMix activation and analytical and production
PCR allocations. ChIP-nexus derives its relinearized PCR precursor
from the printed cut oligo and shows both reciprocal copies.

The [twenty-fourth batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-catalogue-twenty-fourth-pass.tsv)
starts with the two regional RNA ligation boundaries in ChRO-seq.
The pre-PCR model references the incoming cDNA that carries those ends.
ChIRP-seq distinguishes the elution enzymes from physical phase recovery.
ChOR-seq shows the inferred ligating end and washed bead-bound PCR input.

## Review and disposition

1. Read the graph input, fallback declaration, output, and visible step together. Identify the first change the output requires. Record the incoming molecule classes separately from the tubes, droplets, or aliquots that contain them.
2. Check the original article and chemistry supplements named in the protocol's source bundle. Run the required primer scraper and verify useful hits in the originals. Apply the repository's capped breadth-first pass: up to ten minutes and three originals per protocol, across the batch before chasing links. Record exact sections read and direct follow-up targets.
3. Record one disposition for each flagged step: **local model fix** when the current primitives suffice, **shared redesign candidate** when the supported transition cannot be expressed cleanly, **source blocker** when material evidence is unresolved, or **justified fallback** for a reviewed boundary the page describes accurately. State the smallest supported molecular claim and the remaining uncertainty.
4. For a local fix, derive the intermediate and result from the source-supported inputs. Render the checked graph states and run the affected tests, source-oligo guard, and pairing lint as applicable. Preserve physical allocations and source variants.
5. For a redesign, record the affected protocols, a source-qualified example, the missing representation, a negative regression, and which fallback it would retire. Review shared changes across the candidate family before migrating callers. Record source-review evidence separately from implementation and follow the two-reader gate before accepting any confirmed absence claim.

## Parallel work

Use the numbered batches below as the intake order. Assign each worker non-overlapping protocol directories and have workers return their findings against the same fields: protocol and step, current fallback, source locations and revision, supported local change, disposition, redesign proposal or deferred source, and verification. Create the round ledger in `catalogue/curation_rounds/` before starting source curation and keep source review records in `catalogue/source_reviews/`. Merge results centrally and compare recurring limitations before editing shared code.

## Redesign candidates

- **First-cycle copying.** Use HRF-Seq and scDam&T-seq as pilots for a verified primer on a single-stranded input, the copied product, and the newly available opposite site. Check switched cDNA, a forked substrate, and the single physical universal-primer case before consolidating.
- **Several molecular transitions in one operation.** Use sci-CAR-seq or easySHARE-seq for gap fill followed by PCR and MPX or CROPseq-multi for fill, seal, and subsequent copying. Preserve the shared reaction program and reagent inventory while representing each supported molecular change.
- **Regional end geometry and known variants.** Use scCC to test the existing end primitives first. Compare Small-seq and MARIO for single-strand ends and sci-Hi-C and scSPRITE for representative ends in known tag families. Keep the verified example and its applicability visible.
- **Same-mixture contributors and product provenance.** Reuse the overlap-extension rule where it applies. Use PBA to test primer/template ancestry across a bound complex, and smol-seq to test how partial handles become a fully indexed product over successive reactions.
- **Versioned handoffs.** Compare DOGMA-seq, TEA-seq, and the Multiome guide for compatible native stages. Treat the DNBSEQ closure as a source-limited control. Source identity, revision, and the material being transferred determine reuse.

## First 40 protocols

### Batch 1 — Local geometry and defining joins

| Rank | Protocol and model locator | Fallback | Audit target |
| ---: | --- | --- | --- |
| 1 | [smol-seq](../smol-seq__10.1038+s41587-025-02554-7/tools/chem.py#L175) | PCR unavailable, replaced | Pilot complete. Round 2 now consumes the derived partial-handle intermediate. |
| 2 | [scCC](../sccc__10.1016+j.cell.2020.06.037/tools/chem.py#L217) | Adapter ligation unavailable, replaced | Pilot complete. The checked local bond joins fragment dA to the P7 5′ end. Reciprocal sealing remains conditional. |
| 3 | [Proximity barcoding assay (PBA)](../proximity-barcoding-assay-pba__10.1038+s41467-019-11486-1/tools/chem.py#L64) | MAGIC, replaced for reporter extension | Checked landing and copied complexTag on a washed reporter–RCA preparation. Three downstream PCR stages remain open. |
| 4 | [inDrops-2](../indrops-2__10.1093+nar+gkae1312/tools/chem.py#L307) | Adapter ligation unavailable, replaced | The 12-base core and local dA-to-FWD bond are checked. Reciprocal seal and full indexing geometry remain open. |
| 5 | [SaferSeqS](../saferseqs__10.1038+s41587-021-00900-z/tools/chem.py#L203) | Adapter ligation unavailable, replaced at one end | Checked blunt bond and the 8-base primer landing, UID copy and reported seal. Opposite end and recipient end activation remain open. |
| 6 | [Hybrid BAG-seq](../hybrid-bag-seq__10.1186+s13059-025-03790-5/tools/chem.py#L226) | Adapter ligation unavailable, replaced for round 1 | Checked CATG landing and exact local junction. Klenow copy extent remains open. |
| 7 | [sci-Hi-C](../sci-hi-c__10.1038+nmeth.4155/tools/scihic.py#L183) | Adapter ligation unavailable, replaced | Both families have checked conserved end pairing across all 96 published members. A1 remains the complete adapter example. |
| 8 | [Small-seq](../small-seq__10.1038+nbt.3701/tools/smallseq.py#L302) | Adapter ligation unavailable, replaced | Both adapter additions show checked single-strand ends and the joined strand. |
| 9 | [MARIO](../mario__10.1038+ncomms12023/tools/chem.py#L200) | Adapter ligation and preamplification fallbacks replaced | Both RNA ligation end pairs and DP5/DP3 copying are checked. The post-DSN PCR substrate remains unresolved. |
| 10 | [SEC-seq](../sec-seq__10.1038+s41467-023-39367-8/tools/sec_seq.py#L232) | Adapter ligation unavailable, replaced | Checked the guide adapter stem and both local joined boundaries in a representative GEX precursor. |

### Batch 2 — Compound reactions and first-cycle copying

| Rank | Protocol and model locator | Fallback | Audit target |
| ---: | --- | --- | --- |
| 11 | [GAGE-seq](../gage-seq__10.1101+2023.07.20.549578/tools/gage_seq.py#L200) | Adapter ligation unavailable, replaced for the two P5 caps | Checked both caps and traced the local preprimer landing. Opposite primer and blocker geometry remain open. |
| 12 | [EpiDamID](../epidamid__10.1016+j.molcel.2022.03.009/tools/epidamid.py#L212) | PCR unavailable, replaced for DamID PCR | Three checked copies connect the representative cDNA precursor to its duplex. |
| 13 | [Molecular Pixelation (MPX)](../molecular-pixelation-mpx__10.1038+s41592-024-02268-9/tools/chem.py#L111) | MAGIC remains for reporter transfer | Checked both independent pixel-template closures. The gap-fill and seal trajectories remain open. |
| 14 | [MOLseq](../molseq__10.1038+s41598-026-41186-y/tools/chem.py#L125) | MAGIC, replaced for two representative cycles | Checked L2 and L4 joins and the intervening photocleavage. Final SmartSeq3 attachment remains open. |
| 15 | [scSPRITE](../scsprite__10.1101+2020.08.11.242081/tools/scsprite.py#L107) | Adapter ligation unavailable, narrowed | Checked five joins. The Y-even physical ligating strand and final PCR sites remain open. |
| 16 | [CROPseq-multi](../cropseq-multi__10.1101+2024.03.17.585235/tools/chem.py#L286) | MAGIC, replaced for optical phases | Hybridization, copying, sealing and RCA are distinct. Exact arm and seal geometry remain open. |
| 17 | [MC-4C](../mc-4c__10.1038+s41588-018-0161-5/tools/chem.py#L55) | MAGIC, replaced for two ligations | Checked DpnII proximity and HindIII closure. Guide-template overlap PCR remains open. |
| 18 | [10x Fixed RNA Profiling (Flex)](../10x-fixed-rna-profiling-flex/tools/flex.py#L266) | MAGIC remains for antibody-oligo attachment | Checked inferred gel-bead primer landing and local copy through AB8, without assigning the physical attachment. |
| 19 | [Stereo-seq](../stereo-seq__10.1016+j.cell.2022.04.003/tools/stereo_seq.py#L248) | MAGIC, narrowed | Checked both terminal splint sites on a candidate F-strand circle. Native MDA initiation and the separate chip-DNB guide remain open. |
| 20 | [nano-COP](../nano-cop__10.1016+j.molcel.2019.11.017/tools/nano_cop.py#L159) | MAGIC, replaced for supportive RT and motor ligation | Shows cleanup between RT and attachment. Historical priming and ligating geometry remain open. |

### Batch 3 — Regional PCR and precursor states

| Rank | Protocol and model locator | Fallback | Audit target |
| ---: | --- | --- | --- |
| 21 | [sci-CAR-seq](../sci-car-seq__10.1126+science.aau0730/tools/sci_car.py#L241) | PCR unavailable, replaced | Both printed primer arms are checked on representative filled templates after the 72 °C hold. Insert and mixture occupancy remain variable. |
| 22 | [easySHARE-seq](../easyshare-seq__10.7554+eLife.110034/tools/chem.py#L216) | PCR unavailable, replaced | Checked the two cDNA first copies and both primer sites on representative filled RNA and ATAC targets. |
| 23 | [Microbe-seq](../microbe-seq__10.1126+science.abm1483/tools/microbe_seq.py#L134) | PCR unavailable, narrowed | The provisional preprint model shows gap fill and one checked bead landing, with bulk indexing tied to the derived precursor. |
| 24 | [10x Chromium Single Cell Multiome ATAC + Gene Expression](../10x-chromium-single-cell-multiome-atac-gene-expression/tools/multiome.py#L160) | PCR unavailable, narrowed | Initial gap fill and cycling are visible in one program. Composition and sites of the named primer stock remain unassigned. |
| 25 | [scDam&T-seq](../scdam-t-seq__10.1038+s41587-019-0150-y/tools/chem.py#L359) | PCR unavailable, replaced | Both cDNA classes have checked first and later copies in the same reaction. Other components stay with the mix. |
| 26 | [HRF-Seq](../hrf-seq__10.1093+nar+gku167/tools/chem.py#L164) | PCR unavailable, replaced | Pilot complete. The blocked ss precursor, first copy, and subsequent reverse site are represented in one PCR program. |
| 27 | [SMART-seq3](../smart-seq3__10.1038+s41587-020-0497-0/tools/chem.py#L74) | PCR unavailable, replaced for cDNA preamplification | Checked the asymmetric first copies and both sites on the derived duplex. Post-tagmentation indexing remains open. |
| 28 | [10x Visium Spatial Gene Expression](../10x-visium-spatial-gene-expression/tools/visium.py#L146) | PCR unavailable, replaced for Rev F indexing | Both fork arms have checked first copies. The indexed duplex is derived and the short-copy fate is unassigned. |
| 29 | [DBiT-seq](../dbit-seq__10.1016+j.cell.2020.10.026/tools/dbit_seq.py#L293) | PCR unavailable, replaced for cDNA amplification | Two copies, the paired duplex and intervening bead removal are visible. Indexing remains open. |
| 30 | [MARS-seq2.0](../mars-seq2-0__10.1038+s41596-019-0164-4/tools/chem.py#L163) | PCR unavailable, replaced for enrichment PCR | Two checked RT2 first copies, both duplex sites and retained identifiers are visible. |

### Batch 4 — End geometry and source-limited handoffs

| Rank | Protocol and model locator | Fallback | Audit target |
| ---: | --- | --- | --- |
| 31 | [G&T-seq](../g-t-seq__10.1038+nmeth.3370/tools/gt_seq.py#L121) | PCR unavailable, replaced for WTA | Two checked first copies use one physical ISPCR primer and yield the symmetric PCR substrate. |
| 32 | [ChIL-seq](../chil-seq__10.1038+s41596-020-0375-8/tools/chem.py#L271) | PCR unavailable, replaced | Shows both checked primer copies and the paired duplex. The probe/template-switch span stays symbolic. |
| 33 | [Seq-Scope](../seq-scope__10.1016+j.cell.2021.05.010/tools/chem.py#L234) | PCR unavailable, replaced | Two checked first copies derive the PCR1 reference used for paired indexing sites. |
| 34 | [DOGMA-seq](../dogma-seq__10.1038+s41587-021-00927-2/tools/dogma_seq.py#L262) | Adapter ligation unavailable, replaced for GEX | Checked local PN-2000094 geometry and carried the joined product into indexing. |
| 35 | [TEA-seq](../tea-seq__10.7554+eLife.63632/tools/tea_seq.py#L239) | Adapter ligation unavailable, replaced | Checked the PN-2000094 pair, both local bonds, the SPRI handoffs and TT landmarks. |
| 36 | [Pseudo-seq](../pseudo-seq__10.1038+nature13802/tools/chem.py#L143) | Ligation and closure geometry available regionally | Known end roles and a representative spacer-containing circle are visible. Donor activation remains disputed. |
| 37 | [NG Capture-C](../ng-capture-c__10.1038+nmeth.3664/tools/chem.py#L145) | PCR unavailable, narrowed | Shows the actual indexing precursor and regional P5/P7 sites. The primer-borne index is catalog-linked inference. |
| 38 | [MIRACL-seq](../miracl-seq__10.1016+j.cell.2020.08.003/tools/chem.py#L136) | MAGIC, replaced for guide-supported stages | Same-catalog historical guide supports the staged path and a representative A:T join. Study revision and both PCR geometries remain open. |
| 39 | [POINT](../point__10.1016+j.molcel.2021.02.034/tools/point.py#L128) | MAGIC, historical source blocker | Visible input and output bracket an unresolved historical kit edition and adapter set. |
| 40 | [DNBSEQ library circularization](../dnbseq-library-circularization/tools/dnbseq.py#L94) | Circularization topology available | The regional ssDNA circle preserves adapter order; selected strand and splint register remain open. |

The post-560 review exposed a graph renderer gap. Graph-backed workflows now draw declared exact and regional PCR geometry between the original substrate and the product. Unavailable geometry contributes its limitation to the reaction caption. The USER-adaptor page also draws its source-backed successive contacts explicitly, because those contacts use different copies and the full founding-cycle duplex remains unresolved.

Checkpoint 580 was pushed as `07e50bf6`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47206885501) passed while work continued. The [next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-580.tsv) starts by checking exact and regional indexing contacts against the recovered PCR precursor.

The full local site rebuild verified 502 published schematics and resolved all relative links. Five existing documented entries independently failed the visible-sequence gate under the previous and current workflow renderers and were omitted. The count of recorded passes is separate from finished public schematics.

The visible-sequence gate now ignores hidden elements inside a visible reaction SVG. Synthetic coverage checks hidden sequences, nested hidden sequence spans and hidden strand glyphs.

The tighter visibility check produced the same eligibility result across 1,520 locally rendered workflow pages and notes.

Fast-ATAC and Omni-ATAC now distinguish the physical qPCR aliquot from the cycle decision it supplies to the separate production reaction. Use the same distinction when auditing other cited ATAC amplification workflows.

Checkpoint 600 was pushed as `87e78662`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47209903746) passed while work continued on the next batch. Prioritize unreviewed workflows that pass explicit DNA states to analytical and production branches. Check that the retained production material and resulting decision enter through separate ports and that any pre-index gap-filled reference excludes later primer tails.

Checkpoint 620 was pushed as `ecc29484`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47212262618) passed while work continued on the next batch. Follow each branch through its actual extraction, pooling or loading allocation. Show which selected templates are single strands, which primer supplies the first copy, and which opposite sites exist only after that copy.

The end-class checker now checks the full transferred end when a confirmed PCR footprint extends into the shared mosaic end. Keep the two-primer eligibility check separate from physical recovery of same-end classes.

The [checkpoint 640 batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-620.tsv) exercised precursor copies and separate routing for library aliquots and analytical decisions. In the next batch, use source delegation to distinguish primer families from the study-specific index assignments, and check first-copy geometry independently of the final read layout.

Checkpoint 640 was pushed as `7693ebfd`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47215615377) passed while work continued in the [next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-640.tsv).

The [checkpoint 660 batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-640.tsv) recovered several previously inaccessible defining Methods. Continue with the remaining source-linked obligations and make a private verified preview where a source establishes an exact local reaction. Publication still requires the source-backed workflow and sequence gate.

Checkpoint 660 was pushed as `441f02f7`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47218106927) passed while work continued in the [next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-660.tsv).

For the next checkpoint, verify newly added private graphs through their normal protocol test and preview commands. Check their pending source items against the exact cited revision. If a delegate is unavailable, record the original locator and the molecular handoff that can be verified from the defining study.

The [checkpoint 680 batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-660.tsv) records twenty further passes. Checkpoint labels retain their historical numbering. The catalogue-matched count at this checkpoint is 679.

Checkpoint 680 was pushed as `c75b1a4f`. [GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47220937638) passed while work continued in the [next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-680.tsv) began.

The full local site build after the checkpoint 680 audit passed link checking and included 502 finished schematics. It built 465 documented NGS schematics that satisfy the typed graph contract. Five existing pages were omitted by the normal build.


The [checkpoint 700 batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-680.tsv)
records twenty further passes. Before promoting a partial schematic, follow
the exact kit or paper cited for its historical route. Treat repository run
metadata as scoped sample evidence. Preserve mismatched metadata fields and
unassigned exposure conditions, and test the exact local pairing before
assigning a full adapter junction.

Checkpoint 700 was pushed as `d03fff58`.
[GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47223051281)
passed while work continued in the
[next batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-700.tsv).
Prioritize cached chemistry supplements for unfinished notes. Check which
individual reactions they establish and whether they identify the actual
study route before promoting a private component into a public schematic.


The [checkpoint 720 batch](../catalogue/curation_rounds/2026-12-03-molecular-transition-post-700.tsv)
records twenty further passes. In the next batch, prioritize the unpublished
routes where a named adapter or primer is already supported. Draw the
source-backed local contact in its reaction and trace it into its next
physical fraction. Keep source and geometry blockers in the ledger.

Checkpoint 720 was pushed as `b9ce1464`.
[GitHub Pages CI](https://github.com/henriksson-lab/NGS_101/actions/runs/47225493647)
passed while work continued in the
[next batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-720.tsv).


Hybridization now accepts two distinct template inputs when both strands
serve as templates in the next reaction. A one-template hybridization
still requires a structural binding partner. The SOE-PCR neutral example
exercises the two-template declaration through the overlap verifier.


Disabled five entries after source recovery attempts and partial repairs.
MEDUSA still needs the original Methods supplement. Sprox-seq and
GLASS-seq still need their defining Methods and full library geometry.
iSeq still needs its supplemental protocol and the historical kit
originals. fCLIP-seq still needs the defining full Methods and ordered
adapters. The maintainer catalogue retains their evidence and local
models. These five entries already have a recorded pass, and the full
catalogue denominator includes disabled entries for audit coverage.

The [checkpoint 740 batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-720.tsv) distinguishes assembled sequence order from verified molecular closure. Keep closure as a conditional reference when the model establishes order alone.

The [next batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-740.tsv) checks publication failures using rendered workflow metrics and prior repair attempts. Restore visibility when a reviewed workflow already has sequence-bearing reactions. For protocols with no qualifying reactions after attempted repair, record the remaining source work alongside the disabled disposition.
 Reranking unreviewed modules found repeated PCR and ligation fallbacks. Verify both per-reaction scope and aggregate reporting, since one constructor call can generate many reaction instances. A rendered warning leaves the source and molecular disposition open.

Checkpoint 760 includes the publication repair for the Zhang et al. SLiCE example. The intended toy reference order is visible in the reaction, with terminus labels omitted and the topology and covalent closure explicitly unresolved. This recovered the visible-sequence gate after removing the idealized closed-circle endpoint at checkpoint 740.

The [next batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-760.tsv) counts geometry limitations per reaction. Reusing the same geometry object in multiple reactions must not collapse their count. When comparing page warnings, build each protocol in its own process and verify the resulting page title, since some legacy wrappers import a local module named `chem`.

Checkpoint 780 records the CATCH Nanopore workflow warning, the reaction-level geometry count fix, and local publication dispositions. Partial presentation passes retain their source and molecular follow-up in the ledger.

For the next batch, inspect the seven unreviewed documented graphs with no unavailable or regional geometry declarations. Check for explicit unresolved transitions, material fates and readout limits before treating the absence of these constructors as meaningful. Continue notes-only source dispositions independently.

Checkpoint 800 records separate audit evidence for construct endpoints and unresolved material fates. A valid construct endpoint and visible sequence establish publication eligibility. Source review and unresolved transitions remain open where the ledger says so.

The [next batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-800.tsv) finishes first-pass construct coverage and records notes-only publication decisions. Preserve the difference between retrieval failures, inspected originals with outstanding modelling work, and unresolved evidence that still requires review.

Checkpoint 820 also records PLAYR, an explicit assay publication rather than a construct or NGS workflow. The count was rechecked against catalogue slugs and excludes ledger rows without matching catalogue records.

The [next batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-820.tsv) records first-pass scope for the remaining notes-only entries. Keep private model scope, source review, and publication decisions distinct when planning follow-up.

Checkpoint 840 includes the final 21 first-pass entries. Use catalogue-matched ledger dispositions for follow-up, and prioritize private graph reviews with multiple unresolved transitions or geometry warnings.

## Follow-up after the catalogue first pass

The latest ledger entries labelled `partial` cover 110 catalogue entries: 52 notes, 34 documented workflows, 21 constructs, two disabled entries and one assay. This is a starting queue. Other dispositions can also carry open work, including private fixes and bounded source checks. Prioritize a verified rendering gap that affects multiple pages, then source-backed fixes to public workflows with repeated fallbacks. For notes, use the existing source-review records to identify the prerequisites for a publishable model.

Unavailable circularization geometry was counted in the model report but the reaction view could omit its stated reason. The shared renderer now shows that reason at the reaction. The existing model and source disposition still apply.

The [follow-up ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-840.tsv) records verification on EMP cloning. Other direct users found in the initial scan are notes-only or disabled, so their publication readiness remains outside this renderer check.

Abseq exposed a separate reporting gap. Its typed unresolved overlap already carried a reaction warning, but lacked the availability declaration used by the report. The geometry now declares its existing limitation through that interface.

The assembled-site presentation scan flagged QuRIE-seq, CoLa-seq, ExSeq and m6A-SAC-seq for a closer look. Each already has a verified local repair in the ledger. Recompute the ranking on the current site build, compare each flagged page to its previous repair, and inspect remaining reaction gaps before making additional changes. On multi-route pages such as m6A-SAC-seq, check alternate workflows separately from the route that opens by default.

The follow-up distinguishes physical operations from views of co-present components. Use unchanged generic inventory steps for the latter and preserve limitations on source formulation and allocation. Keep unresolved-transition warnings when the source describes an actual physical operation whose implementation remains open.

The local site build completed with 593 of 593 diagram pages built, 503 published schematics included and all relative links resolving. It ran with the shared circularization and overlap-report fixes; subsequent protocol edits have their focused build and gate results in the follow-up ledger.

DAb-seq shows a case where the model needs to express one source-qualified terminal contact without inventing the other. The existing regional PCR constructor requires an exact forward contact and a named reverse region. A future contact declaration should support either primer orientation and require the source-qualified precursor, a strand-specific footprint, and an explicit unresolved opposing contact. It can verify the represented local pairing independently of validating amplification or the final product. DAb-seq already has a conditional P7 reference panel, now identified from each antibody-library PCR warning. Preserve that qualification when testing the general representation.

The shared PCR model now supports one verified contact on either strand of a declared duplex template. The renderer shows the opposite site as unresolved and omits an amplicon boundary for this geometry. The independent chemistry check still reports full PCR geometry as unresolved. Synthetic forward- and reverse-facing fixtures exercise the graph workflow. DAb-seq retains its conditional reference panel, since its source record establishes a footprint on a representative copied tag while the full precursor geometry remains open.

The chemistry report now includes a separate claim for the local primer contact and recomputes its landing on the declared strand. Its assessment applies to paired bases, so ambiguity confined to an unpaired 5′ tail does not make the contact itself conditional. An inferred primer or inferred paired template region still makes the local claim conditional. The full PCR claim remains unresolved.

Checkpoint 860 records 20 follow-up dispositions. The compatibility pass retained regional evidence for STRT-seq-2i and MAESTER and confirmed that MIRACL-seq still needs precursor geometry. NEAT-seq now exposes both reporter branches in its private preview.

The next follow-up will prioritize source obligations still open in public workflows and verify each against its actual reference. Start with CoLa-seq Tables S4/S5, QuRIE-seq antibody-tag and bead evidence, ExSeq delegated preparation, and the historical Mission Bio revision for DAb-seq. Previously failed source routes remain recorded. Look for an independent original or an accessible cited revision before making further molecular claims.

The [checkpoint 880 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-860.tsv)
records source follow-up and PCR precursor repairs. In the next batch, look for
unavailable PCR geometry built from a synthetic template, matured library or
empty view while the incoming material already has usable evidence. Preserve
strand topology and physical mixture membership through workups and aliquots.

The [checkpoint 900 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-880.tsv)
records twenty PCR precursor reviews. The unavailable geometry renderer now
accepts the workflow's existing molecular views, including modeled mixtures.
Continue where a finished library stands in for native template geometry.
For shared builders, inspect real callers and their input states before changing
defaults. Preserve local contact views when they represent evidence about the
declared incoming material.

The [checkpoint 920 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-900.tsv)
records twenty further PCR input reviews. Some apparent exact sites were verified
on the final library only, as in microSPLiT. Use the supported native precursor in
the reaction and keep the final-library readout separate. Continue replacing
remaining misleading substrate drawings, then revisit the open source and
native-contact decisions on the affected public pages.

The [checkpoint 940 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-920.tsv)
records twenty reviews across source recovery, PCR and ligation. Preserve known
end preparation and model each supported incoming class when a stock or sealed
junction remains open. Check guide revision and stock applicability before
transferring an adapter assignment across kits.

For the [next ligation batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-940.tsv),
use the unavailable geometry constructor with source-supported reactant scenes
when those scenes already exist in the graph. Use a typed known-end geometry
when the reviewed source establishes it. Keep compatibility claims bounded to
the source revision and reagent stock.

Checkpoint 960 completed the twenty reviewed ligation entries in that ledger.
Use the geometry view to show known substrate ends and a distinct stock where
the source names it. Extend exact contact declarations when a matching original
establishes them, as in the v3 ZipSeq transcript branch. Follow up on blocked
historical stock revisions and delegated methods before assigning junctions.

The [next ligation batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-960.tsv)
covers unresolved regional contacts and kit-adapter inputs. Reuse the exact
graph material at the ligation entry, including selected aliquots and prepared
complexes. Keep source-reported local recognition tracts visible where their
complete oligos or occupied registers remain open.

Checkpoint 980 records twenty more reviews. Keep upstream preparation warnings
out of reactions that consume the already prepared material, as in DNBSEQ
denaturation. Continue checking local contacts and historical adapter stocks
where their resolution changes the molecular diagram or publication status.

The [next ligation batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-980.tsv)
checks platform handoffs and unresolved contact registers. Carry states through
cleanup, splitting and QC allocation when they represent the same molecular class.
Record whether a limitation affects an exact stock assignment, a local contact
view or the publication gate.

Checkpoint 1000 records twenty reviews. Prefer a verified local nick or cohesive
contact when the ordered strands support it, as in Telo-seq and the first SPRITE
ligation. For unresolved later contacts, carry the actual prior-round product
and each established stock strand into the view. Continue with the remaining
fallback call sites and catalogue entries whose repairs still depend on sources.

The [next batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1000.tsv)
includes circularization and proximity ligation. Check which protocol graph
the normal page builder calls before changing a shared fallback. Test closure
topology independently of an exact primer or end-sequence assignment and carry
the resulting template through cleanup into amplification.

For the follow-up after checkpoint 1020, start with active graph gaps that
affect a published schematic and disabled entries whose specific source or
publication blocker can now be resolved. Treat unused fallback branches as
code cleanup. Re-check source and page status separately for each protocol,
even where a previous ledger already records a bounded review.

The [post-1020 batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1020.tsv)
starts with disabled protocols that have a concrete source or model gap.
Use an applicable original to resolve it and check the normal publication
path before changing catalogue status. Record partial repairs and their
remaining blockers where the complete route is still open.

Checkpoint 1040 records twenty repairs to disabled entries. The affected
entries retain their private status while applicable source, library or
read-geometry requirements remain open. Prioritize recoverable defining
supplements and exact historical kit assignments in the next source pass.

The [post-1040 batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1040.tsv)
continues disabled-protocol source recovery and fixes graph inputs when the
reviewed text establishes a distinct intermediate. Check the identity of
new originals before using their sequences or changing publication status.

Checkpoint 1060 records twenty reviews. Every current catalogue directory now
matches at least one molecular-transition ledger row. A ledger entry records the
bounded scope of a review. The next batch should prioritize unfinished protocols
where a recoverable original can close a publication blocker. For remaining PCR
fallbacks, prioritize a verified local primer contact and an explicit product
state wherever the reviewed sources establish them.

The [post-1060 batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1060.tsv)
starts with disabled workflows whose published methods may establish specific
adapter or primer contacts. Check first whether those contacts resolve a
publication blocker and record the precise outstanding dependency if they do not.

Checkpoint 1080 records twenty reviews. TAP-seq and QuantM-tRNAseq show where
published primers establish a local contact on a preceding product, even with
an unresolved insert or second contact. Continue testing those relationships
against the actual input material. For source-limited protocols, prioritize
cited originals that would change the publication decision and record which
individual step they can establish.

The [post-1080 batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1080.tsv)
includes notes-status entries with existing private graphs. Prioritize routes
where a defining or delegated original can establish an occupied contact or
close a remaining publication gate. Check the normal page verifier before
changing catalogue status.

Checkpoint 1100 records twenty reviews. The Duplex-Repair note now renders
each assay contact in its own diagram block. The CI renderer had paired the
last row of the first contact with the first row of the second contact when
both were in one block. The source-free renderer suite passed after the fix.

Continue with notes-status workflows and prioritize concrete gaps that
previously prevented publication. Where a consulted original resolves a
specific step, carry its molecular output into subsequent reactions and
verify the complete route before changing publication status.

The [post-1100 batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1100.tsv)
starts with existing private graphs where a kit version, input intermediate,
or occupied contact is unresolved. Establish which step each available
original supports and verify the resulting route before changing its status.

Checkpoint 1120 records twenty reviews. The linked Drop-seq and 3P-seq
protocol revisions established specific molecular contacts during this pass.
Prioritize similarly identifiable originals for notes-status and disabled
protocols. Record the scope of each source claim at the step it supports
and check the full publication gate once the local correction is in place.

The [post-1120 batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1120.tsv)
continues with candidate contacts in end-selection and targeted-capture
workflows. Verify which cited revision supplies the relevant contact and
which read architecture the defining experiment reports.

The post-1120 reviews found three different causes of empty PCR drawings.
Inspect the instantiated reaction first. Remove dead fallback branches, as in
TERA-seq and ChIRP-seq. When the preceding operation establishes a partial
molecular state, carry that state through any physical cleanup and aliquot into
the PCR. Check the context of each printed primer name against the actual
reaction recipe. Where a computational match depends on an unverified precursor,
show it as a conditional contact and identify the specific evidence needed to
establish the occupied site.

Start the next batch with the Poly(A)-seq and CARLIN index amplification inputs.
For each, compare the defining recipe with its cited sources before assigning
stock identity or binding geometry.

Checkpoint 1140 records twenty reviews. Distinguish a source-defined
first-strand cDNA product from a duplex that becomes available during PCR.
The [post-1140 batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1140.tsv)
tracks that distinction across separate library branches and records which
historical kit or supplement would establish the remaining contacts.

Use a single-strand Scene for a recovered first-strand cDNA PCR input.
The PCR renderer draws both strands for a Construct, so passing a Construct
for this input adds an unearned complement. Verify strand count in the rendered
geometry as well as running pairing lint.

Checkpoint 1160 includes twenty reviews. The next batch prioritizes actual
PCR input and output states whose topology or local sequence can be verified
against defining and delegated originals. Compare the historically named kit
and revision with the source recipe before assigning primer stock identity.
When separate conditional contacts are supported, render each pair in its own
panel and check the reaction input independently.

The [post-1160 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1160.tsv)
starts with protocols where printed primers establish a local contact on a
conditional copied or adapted strand. Keep the actual precursor in the
reaction and record which copied interval, adapter retention, or historical
kit identity would establish that contact for the study.

The post-1160 reviews also exposed an inventory gap in a continued PCR.
The current port count can include nucleotides, so it does not by itself
establish that two primer contributions are present. Check the actual
molecular roles and stock lineage when reviewing compound or resumed PCR.
Before tightening the shared verifier, inventory existing primer-mix and
single-species callers and identify which need more precise declarations.

Checkpoint 1180 records twenty reviews. The next batch starts with POINT
and checks PCR handoffs alongside the primer-stock inventory. Carry the least
specific molecular state supported by the defining recipe and record
conditional contacts independently when they require copied regions or
historical stock assignments.

The [post-1180 batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1180.tsv)
starts with POINT and reviews primer ports. A runtime inventory constructed 811
default protocol graphs and saw 1,385 PCR steps. Four reactions would fall
below a count of distinct structural oligo inputs. Review Stereo-seq,
SNARE-seq, nscR and HybriSeq for the role of each stock. The inventory excludes
28 entries without a uniquely discovered graph and does not cover alternate
branches that their default builders do not instantiate.

The shared constructor now counts distinct structural oligo inputs. The
repeat inventory after the four stock corrections constructed all 811
discovered default graphs and their 1,385 PCR steps without a primer-port
failure. The shared regression covers repeated oligo ports and non-oligo
structural reagents. Continue checking alternate entry points through the
regular site build and protocol suites.

Review the single-species declarations as well as the port count. The
default-graph inventory found 64 such reactions after the SUM-seq fix.
Start with declarations labelled as primer pairs or pools. Check the
source before deciding whether a degenerate family uses one symmetric
primer role or whether the reported reaction combines multiple primer roles.

The full local site build with the stricter primer-port check built all 595
diagram pages and published 503 schematics. The 466 typed NGS pages passed
their publication contract, and all relative links resolved. Protocol edits
made after their page builder finished were checked with targeted builds.

For the next checkpoint, return to disabled and notes-only entries with
concrete source prerequisites. Prioritize a verified reference or kit
document that can close a visible workflow gap or make a normal page
eligible for publication. Rerun the publication gate before changing
catalogue status. Keep the primer-port verifier in the regular test path.

Checkpoint 1200 records twenty reviews. The final default-graph inventory
again constructed 811 graphs and 1,385 PCR steps under the new primer-port
rule. The source checks distinguish a single fixed primer, multiple
directional roles from one variable pool, and mixtures of distinct primers.

The [post-1200 batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1200.tsv)
starts with disabled workflows. A new conditional reference may resolve a
comparison and still leave a publication blocker. Run the normal
sequence-bearing step check on the page before changing status, and record
the specific missing input or authority that matters to the reaction.

The disabled-entry inventory checked 87 catalogue rows against graph
problems and existing preview files, including nine entries without a
uniquely discovered graph. It found no entry showing both zero graph
problems and a sequence-bearing visible reaction in its available preview.
Use that inventory to prioritize named source blockers, and rebuild and
check each individual entry before drawing a publication conclusion.

TAB-seq exposed a publication-gate follow-up. The current visible-sequence
metric sums fixed bases across a reaction, so several isolated illustrative
bases can reach its threshold. Check whether the verifier can distinguish one
continuous sequence on a displayed strand from dispersed end bases and
single-site chemistry examples. Compare candidate rules across existing public
pages before changing the gate, including strands rendered one base per SVG
element.

The [post-1220 batch](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1220.tsv)
includes the first repairs from that comparison. Run
`python3 tools/audit_protocol_presentation.py --site _site --built-only --format tsv`
on a fresh site and compare `visible_sequence_steps` with
`visible_contiguous_sequence_steps`. The latter requires six consecutive
concrete bases on one displayed strand in a visible reaction. The initial
503-page comparison flagged 12 entries for review: NEBNext EM-seq v2,
redBS-seq, EMP cloning, TLA, scRRBS, DRIP-seq, STARmap, snHi-C, NicE-seq,
NG Capture-C, Tri-C and Pore-C. DRIP-seq now passes the diagnostic with its
documented intact restriction site. Review the other flagged workflows
against their sources before enforcing the new check at publication. Keep the
aggregate metric for presentation triage.

Use the longest-run column when interpreting the six-base diagnostic.
STARmap's published five-base SEDAL junction is a real sequence in a reaction.
Its original Tables S1/S2 remain open for complete probe orders. This case
shows why the diagnostic threshold needs source review before it becomes a
publication rule.

The publication rule accepts three consecutive known bases on one displayed
strand in the input or output of a visible reaction. This handles the intact
NicE-seq three-base recognition example, STARmap's five-base junction and
EMP cloning's intact DpnI input while excluding dispersed bases and truncated
dinucleotide ends. All 503 local copies of pages in the assembled catalogue
report passed the new rule. The six-base report remains a review signal.

Checkpoint 1240 completes the current 20-row ledger. An exact-directory
comparison against the molecular-transition ledgers found entries for all
839 catalogue directories. Those entries include capped passes and repeated
reviews. For the next batch, prioritize the latest unresolved blockers with
specific original-source targets, including disabled notes-only entries
whose original kit documentation is now available.

Use `python3 tools/audit_protocol_sources.py --open-sources` to queue
individual relevant originals by recorded availability. It emits source
locators and reasons and lists disabled protocols first within each
availability class. Run the existing `--pending` report for catalogue
entries that still need a structured review file. Ledger coverage, source
inspection and schematic publication are separate completion checks.

Checkpoint 1260 records twenty further bounded reviews in the
[post-1240 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1240.tsv).
iSeq, multiplexed HT-SELEX and Halo-seq gained normal private build entry
points. The disabled source queue now reports 78 available original rows
and 99 unavailable rows. Prioritize unreviewed sources that can establish
actual reaction geometry or source applicability, and keep analytical
supplement scope separate from procedural coverage.

Checkpoint 1280 returns to public workflows with source-backed gaps,
including compound operations that hid distinct material transfers or a
different PCR input. CUT&RUN.ChIP now has a private schematic and is
disabled while its ordered adapter and primer assignments remain open.
The catalogue contains 247 notes-stage entries and 88 disabled entries.
For the next batch, give notes-stage entries with an available defining
original and documented oligos priority alongside disabled entries with a
specific recoverable blocker. Build and verify the resulting workflows
through the normal protocol entry point before changing status.

Checkpoint 1300 concentrates on private drafts with a documented reaction
or source that can improve them. In several cases the source identifies a
short primer contact or an adapter class while leaving the actual molecule
and template assignment open. Preserve those distinctions in private
schematics and disable entries that still fail publication. The
[post-1280 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1280.tsv)
records the source reviewed and remaining blocker for each pass.

For the next batch, use the open-sources report to prioritize available
oligo tables, cited kit revisions and delegated step descriptions that can
resolve a library handoff. Check the original's contents and role before
using it to assign a physical molecule. In this batch, EndoVIPER Table S15
proved to be a computational trimming list, while the hyRAD predecessor
manual supported a conditional PCR model. Keep catalogue status and the
source review open until the publication checks and original-source scope
are satisfied.

Checkpoint 1320 incorporates verified delegated originals and physical
handoffs into private models. The [post-1300 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1300.tsv)
records the remaining primer and publication blockers. Study-specific
volumes and workups take precedence over a vendor recipe. Run metadata
can establish acquisition for a matched sample without establishing
library primer chemistry or individual sample indexes.

For the next batch, prioritize the exact original for each unresolved
ligation, PCR contact or occupied sequencing end. Use publisher
supplement records, documented author copies and matching vendor
revisions to repair access before searching for further indirect
evidence. Record when a source establishes a separate assay rather than
a handoff used by the modeled protocol.

Checkpoint 1340 records source-backed changes from local primer contacts
through library preparation and loading. Its
[post-1320 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1320.tsv)
identifies the exact source and remaining publication blockers.
Keep representative products and verified local contacts in the workflow
while retaining uncertainty about other members in the physical sample.

For the next batch, give priority to protocols whose latest review lists
one specific source or molecular blocker that can plausibly be resolved
in a capped pass. Check the original document's scope and revision,
rebuild the normal protocol preview, and evaluate the publication
findings after the repair. Continue recording source-limited protocols
with open evidence and without promoting incomplete workflows.

Checkpoint 1360 added recoverable publisher supplements with checked
library contacts, including the RNA Bind-n-Seq RT contact and the NGGM
Code1 priming regions. The
[post-1340 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1340.tsv)
records the source and remaining limits for all twenty protocols.

For the next batch, use publisher supplement identifiers and explicit
vendor versions to prioritize sources that can resolve a concrete
library or verification blocker. When a recovered original supports a
contact, compute it on the applicable substrate and carry the selected
product into the next reaction. Check after each pass whether the
remaining findings require source acquisition, molecule reconstruction
or acquisition evidence.

The [post-1360 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1360.tsv)
records the private repairs and open publication requirements. A paired
placeholder can preserve known strand polarity and recovered end geometry
through a cleanup or ligation. Keep a representative sealed product tied
to the branch that supplies both mating ends. When an original shows a
validation duplex or an acquisition layout for one branch, carry that
evidence only on the matching material or run.

In the next batch, prioritize fallbacks where a printed ordering strand,
restriction diagram or directly cited procedure can establish a concrete
molecular boundary. Check whether the repaired state survives the next
operation in the rendered graph. Record unresolved downstream boundaries
and check their cited originals before considering public reads.

Checkpoint 1400 records local molecular and physical repairs in the
[post-1380 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1380.tsv).
The first PCR cycle can expose a newly created primer site even when the
whole amplification remains unresolved. Verify the starting strand,
extension direction and copied region before adding that view. Preserve
physical cleanup, quenching and aliquot handoffs as distinct operations
when the same source supports them.

In the next batch, prefer protocols without a recent bounded repair when
their original source can plausibly settle a specific fallback. Revisit
an earlier repair when a newly checked original or an unmodeled source
step changes a concrete molecular or physical claim. Record which
missing source, occupied site or acquisition assignment still gates
publication.

The coverage cross-check after checkpoint 1400 found at least one
molecular-transition TSV entry for each of the 839 current catalogue
directories. This establishes prior triage coverage. Hundreds of
protocol modules still contain explicit unresolved PCR geometry, and
notes-only and disabled entries still need publication review. Use the
latest per-protocol entry and actual verifier findings to select the
next repair, especially when a directly cited original can settle it.

Checkpoint 1420 records the recovered CoLa-seq oligo table, supported
reaction boundaries such as the ChAIR GEX workflow, and remaining
publication dependencies in the [post-1400 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1400.tsv).
For the next batch, give priority to protocols where obtaining a named
supplement or cited original can resolve a publication finding. Where
the evidence establishes only one primer contact, retain the native
substrate and show the contact on a qualified strand. Where a guide and
study differ, retain the study's physical preparation and document which
guide detail still applies.

Checkpoint 1440 records additional local contacts and verified physical
handoffs in the [post-1420 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1420.tsv).
For the next batch, give disabled and notes-only entries priority when
a recoverable original could settle their publication blocker. Recheck
the graph and visible workflow after each repair. A first-copy contact
should point to the source-qualified input strand and state what must be
copied before the next primer can bind. Cleanup and sampling should
preserve the retained preparation and record the other physical fractions.

Checkpoint 1460 records recovered defining supplements and conditional
kit-family handoffs in the [post-1440 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1440.tsv).
The catalogue currently has 200 disabled and 135 notes-only entries.
Continue to prioritize disabled entries whose latest blocker names a
specific original that can be retrieved. When exact chemistry remains
proprietary, record which molecular boundaries the named kit and study
actually establish. Keep any result from a vendor example scoped to the
matching sample branch, stock and step.

Checkpoint 1480 records twenty repairs to disabled workflows in the
[post-1460 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1460.tsv).
For the next batch, use the unresolved source or precursor named in the
latest ledger to choose the first step to repair. Check the version and
occupancy before upgrading adapter or primer evidence from a conditional
model to the native workflow. When a recovered original provides the
missing component, follow it into the next reaction so that the diagram
shows the actual handoff. Recheck publication eligibility after each repair.

Checkpoint 1500 records source-version corrections, repairs to unfinished
schematics, and bounded review of Mosaic-seq's defining-source blocker in the
[post-1480 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1480.tsv).
For the next batch, give priority to protocols where an accessible original
can resolve a named publication problem. For a recently repaired protocol,
reopen the row when a new source can establish the actual material or close a
specific unresolved handoff. Keep broader catalogue coverage in the rolling
queue, including notes-only records with a source-backed route to a first
connected workflow.

Checkpoint 1520 records verification of selected primer contacts, physical
library splits and additional private workflows in the
[post-1500 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1500.tsv).
Prioritize the next protocol when a newly available original can verify its
native reaction or settle a publication blocker. For a notes-only entry with
a suitable defining source, establish a connected workflow and run the visible
sequence and library checks before considering promotion. Record the specific
unresolved molecule, acquisition detail or procedural original in the ledger.

The [post-1520 ledger](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1520.tsv)
tracks the current round. Use its private workflow repairs to identify the
next procedural original or missing molecular handoff. For PCR fallbacks,
check whether the available source supports a contact on the incoming
strand, on a derived copy, or only on a reference library. Render the
contact at that stage and retain any source-supported nick or gap in the
incoming material.

Use the latest source-review status alongside the molecular-transition
ledger to select follow-ups. A bounded pass can improve a model while
leaving its source review open. At checkpoint 1540 preparation, the source
audit reported 839 catalogue entries, of which 21 were reviewed, one had
an accepted missing-information claim, 467 were in progress, 348 were
blocked and two were pending. Track closure against these per-protocol
records as well as the rolling count of reviews.

Checkpoint 1540 records twenty reviews in the post-1520 ledger. The GBS
model can check both primer contacts after deriving a selected filled
duplex from the nicked input. Boyle DNase-seq can check ordered copying on
a continuous reference while the native linker junction is still open.
For the [post-1540 round](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1540.tsv),
start with the remaining PCR fallbacks where contact stages are blurred.
Reuse `PrimerExtension` for one physical strand when the source supports
its input and primer. Where primer identity is conditional, derive the
copy and later contact in the reference view and keep the source workflow
qualified. For mixed preparations, check which subpopulation each
represented copying step follows.

All 839 current catalogue directories occur in at least one dated
molecular-transition ledger. Use the latest recorded blocker to choose
follow-up work. At checkpoint 1540, a code search found
`PCRGeometry.unavailable` in protocol tools for 302 documented, 146
disabled, 77 notes-only, six construct and one assay entries. Use these
matches to find candidates. Inspect the incoming material, geometry and
source scope before deciding whether each fallback can be replaced.

The post-1540 reviews found three recurring reasons to keep an
unresolved contact: conflicting study and vendor part numbers,
an unspecified historical kit revision, and unknown primer occupancy
on a mixed preparation. Record which reason applies at the step.
Use the source to check reagent identity and reaction type before
working on the window of paired bases. For example, a named WGA
mix can support one primer component and a copying operation while
its contact bases remain unresolved.

Checkpoint 1560 pushed the twenty post-1540 reviews. In the
[post-1560 round](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1560.tsv),
begin with explicit adapter-ligation fallbacks. Check the actual
ligation-ready substrate and adapter ends, including polarity and
modifications, before drawing the sealed product. Use symbolic
interiors where the evidence establishes the ends alone. When the
study names a kit, follow the applicable revision and record any
study-specific substitutions. Keep an unresolved junction scoped to
the part the cited originals leave open.

At checkpoint 1560, a code search found 103 lines referencing
`AdapterLigationGeometry.unavailable` across 86 catalogue directories
(51 documented, 29 disabled, and six notes-only). Prioritize steps
where an identified source can resolve the native end or junction.
Record each candidate's source and step in the ledger before deciding
whether the fallback is still warranted. A line count is a cue for
inspection and can include a helper used by more than one reaction.

Checkpoint 1580 records twenty reviews in the post-1560 ledger.
For the [post-1580 round](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1580.tsv),
continue from the remaining adapter-ligation fallbacks and check the
handoff into each ligation. Show the source-supported precursor and
the end of the actual adapter stock when identified. When a vendor
reference supports a candidate contact, keep the reference tied to its
own revision and carry the native material into the next documented step.
Use any newly recovered original to update both the schematic and the
current source-review record.

Checkpoint 1600 records twenty post-1580 reviews. The
[post-1600 round](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1600.tsv)
continues with named ends and stocks that can be checked against an
original. Track recovered material and its modifications through
cleanup into ligation and the next library step. If a guide gives a
different revision or describes a different branch, keep the resulting
geometry in a qualified reference view. Record which part of the actual
ligation remains open and why.

At checkpoint 1620, the same code search found 77
`AdapterLigationGeometry.unavailable` references across 65 catalogue
directories (40 documented, 21 disabled, and four notes-only). Once a
local contact has been checked, identify the still-open stock, register
or backbone seal in the ledger. A retained fallback with a narrowed
reason remains a follow-up when further source evidence becomes available.

Checkpoint 1620 records twenty post-1600 reviews. In the
[post-1620 round](../catalogue/curation_rounds/2026-12-04-molecular-transition-post-1620.tsv),
check whether each unresolved adapter step can preserve a known substrate
end, a known adapter end or a checked local sealed product. Show that
evidence at the corresponding workflow step. Where preparation and
ligation occur in one physical reaction, keep the same stock and mixture
through both molecular states. When the evidence supports a reference
only, record the remaining native reagent or junction as an open item.

Checkpoint 1640 records twenty post-1620 reviews. In the next batch,
prioritize ligation gaps where the named kit has multiple revisions
or the stock is split into views of the same reagent. Check the actual
reaction order and library cleanup against the cited originals. Use a
separate reference view for a later kit revision and keep unresolved
historical ends or registers in the ledger.

The post-1640 review leaves 67 direct adapter fallback calls in 55
catalogue directories at the pre-push scan. For the next batch, give
priority to fallbacks where a published figure or an exact kit manual
can establish an end or contact. Inspect diagrams alongside text.
Keep the scope of any inferred contact separate from the stock
composition, exact occupied register and sealed product. Where a cited
original is inaccessible, preserve its identity and recorded retrieval
outcome so the later pass starts from the actual blocker.

Checkpoint 1680 records twenty source-bounded reviews after 1660.
The next pass checks remaining adapter fallbacks for distinct input
stock, reaction and recovered product states. Where an adapter is
obscured by a kit name, look for a source-qualified original figure or
ordering table before assigning it. Continue to the ranked PCR geometry
queue alongside adapter entries awaiting an identified original.

The checkpoint 1700 inventory matches all 839 catalogue entries to a first-pass
ledger. It includes 135 notes-only and 200 disabled entries. The direct search
for calls to `PCRGeometry.unavailable` found 717 across 531 catalogue
directories, including 77 notes-only entries. In the next batch, give
priority to notes-only entries where the defining and delegated originals
are available and the PCR fallback is a concrete publication blocker.
Verify which contacts belong to the incoming strand and which appear on
the first copied product. Keep exact sealed products and publication
decisions tied to their own evidence.

Checkpoint 1720 records twenty notes-only repairs and publication reviews.
Each entry remains in the catalogue as disabled with its publication
blocker in the ledger. Continue with the remaining notes-only entries,
prioritizing those with reviewed primer orders and a concrete remaining
gap. Assess whether the actual selected workflow can pass publication
checks after each repair.

For the batch after checkpoint 1740, prioritize notes-only entries where
the original method, delegated preparation and oligo table are already
available. Check whether the end-to-end route can pass the actual graph
and visible-sequence publication checks. Treat an isolated primer contact
or a reconstructed vendor example as a scoped repair. Record the exact
remaining source or model task for each disabled entry so the next round
can target that task directly.

Checkpoint 1760 records twenty further repairs and publication reviews.
For the next batch, give priority to protocols where reviewing a directly
cited original could resolve the last missing reaction or read assignment.
For kit-dependent handoffs, record the study version and stock assignment
separately from later vendor references. A kit-family reference can support
the order of operations while historical oligo contacts remain open.

For the batch after checkpoint 1780, use each repair's remaining blocker
to distinguish a source-access task from a missing molecular model. When
a directly cited original is accessible, read it before adding another
conditional reference. For models with reviewed orders and known ends,
trace the actual precursor into the final library and test that route
against the publication gates before changing its status.

Checkpoint 1800 records twenty repairs and source reviews. Several remaining
models now have an explicit precursor or acquisition plan and still need
the original oligo inventory. In the next batch, prioritize the directly
cited supplement or historical kit version that could close each gap.
Separate study-wide instrument lists from run assignments for the modeled
library. If a biological subset was defined computationally, verify the
actual source preparation before modeling that subset as a physical route.

Checkpoint 1820 records twenty source reviews and repairs. For the next
batch, review the remaining notes entries alongside disabled entries where
the cited originals are already available. Prioritize a verified library
handoff or primer contact that can remove a specific publication blocker.
Keep evidence from adjacent library branches separate, including run
settings reported for a different preparation. A partial repair stays
private until its source, molecular workflow and publication checks pass.

Checkpoint 1840 revisited both private and public entries. The catalogue
directories all have at least one exact match in the round ledgers. Use
those matches as an inventory of past work. For the next batch, prioritize
disabled and notes entries with an actionable source target, alongside
public entries whose latest review still flags an opaque reaction.
For each candidate, identify the specific remaining publication or
molecular obligation before opening the sources, then record which
evidence changes that obligation. A positive local contact or assigned
read role can improve a model while a separate source obligation stays open.

Checkpoint 1860 paired source review with repairs to several conditional
primer contacts, read-role declarations and physical library handoffs.
For checkpoint 1880, prioritize source evidence that can settle whether
the remaining limitation is an unassigned sample choice, an inaccessible
original, or a gap in the executable workflow. Read-role declarations
should use the reported acquisition, while kit cycle capacity and later
read processing stay separate. Recheck source coverage and visible
reaction sequence on any candidate for publication.

Checkpoint 1880 recovered original Methods for several disabled entries
and preserved their exact locators for later retrieval. The next batch
should prioritize retrieved originals that can connect a complete
library workflow, alongside public pages where a known reaction is still
opaque. Public archive records can support instrument and layout when
their sample assignment is verified. Record unmatched runs as source
leads and keep study-specific cycle and primer assignments open.

Checkpoint 1900 revisited public schematics as well as disabled entries.
For checkpoint 1920, prioritize the remaining opaque reactions whose
originals specify separate molecular operations or distinct sample fates.
Verify the retained material through each step before changing coverage.
Record any remaining publication blocker, including an unverified kit
edition, native primer contact or uninspected original.

Checkpoint 1920 focused on the remaining opaque reactions in documented
schematics, including retained enzymes and primers, phase recovery, and
platform loading. Use the next batch to check protocols with residual
fallbacks against the exact section of the original that describes the
operation. Where a named kit delegates a reaction, keep the guide
revision and application limits visible. Track vendor reference chemistry
through the preparation without assigning unresolved historical stocks.

Checkpoint 1940 distinguished missing physical recovery from missing primer
geometry in both public and disabled protocols. For the next batch, follow
the actual retained preparation across each workup. Where an operation is
source-supported but a kit's historical primer or adapter is unassigned,
record the exact missing contact and keep vendor examples conditional.
Prioritize cases where a cited original can settle that contact or where
an unsupported physical split misstates what enters the next reaction.

Checkpoint 1960 found source-supported treatments and recoveries that had
been hidden in reagent labels or attached to the wrong product. In the next
batch, review the preparation around each fallback for a misplaced transfer,
a missing precursor, or a guide used outside its applicable route. Prefer
originals that can determine both the incoming molecular state and the
specific evidence limit at the operation.

Checkpoint 1980 made native material continuity explicit through extraction,
quench, pooling and recovery. The next batch should prioritize places where
the visible sequence pertains to a representative construct but known ends,
features or co-carried products disappear before a later reaction. Check the
original and any directly delegated workflow before assigning those features.
Record the specific historical contact if it remains unresolved.

Checkpoint 2000 traced pooled preparations, analytical aliquots and
reaction stops across related single-cell methods. In the next batch,
prefer cases where a verified source distinguishes a reagent mixture from
a reaction, or PCR selectivity from physical removal. Preserve the
protocol's own version and record what the evidence can establish about
its actual incoming strands.

Checkpoint 2020 separated well pooling, serial cleanup and QC in ATAC
workflows. For the next batch, prioritize unresolved preparation-to-
acquisition transitions, including a named platform conversion or an
inherited cleanup. Check the original guide revision and keep unresolved
historical stock identities explicit. Verify the retained sequencing
material through each modeled handoff.

Checkpoint 2040 extended the modeled library handoff into platform-specific
loading, including separate priming and analytical fractions. In the next
batch, prioritize sites where the known read orientation or surviving
library features can be verified before and after the platform transition.
Use the cited historical revision for study-specific assignments and keep
later guides conditional where the study does not identify a revision.

Checkpoint 2060 combined long-read library handling with original
chromatin-contact workflows and their analytical branches. Next, prioritize
cited predecessor gaps and logical product classes that disappear without
a reported physical separation. Keep analytical results distinct from
the material carried into production or sequencing.

Checkpoint 2080 resolved several compressed chromatin-contact workups
and independently prepared sequencing inputs. For the next batch, look
for remaining unsupported carryover and recovery claims in source-backed
ligation and enrichment workflows. Check directly cited procedural
originals before assigning kit-specific ends or making use of public
sequencing reads.

Checkpoint 2100 separated assay aliquots and tube handoffs from the stock
carried into subsequent reactions. The next batch should prioritize the
15 entries still marked `notes` in the maintainer catalogue. Check for
source-backed schematic repairs first. Record a specific review blocker
before switching an entry to `disabled`. Track these dispositions
alongside the continued molecular audits of existing schematics.

Checkpoint 2120 recorded publication dispositions for all 15 remaining
notes-only entries. Their source and model blockers stay in the round
ledger. For the next batch, use the presentation audit and the publication
checks to prioritize documented schematics with a visible gap at a
preparative transfer. Also revisit disabled entries when an identified
original or a verified molecular model can resolve their blocker.

Checkpoint 2140 found several preparations where capture, washing and recovery
were compressed into one operation. In the next batch, prioritize the source
boundaries that determine which material actually enters amplification.
Check kit revisions and delegated methods when the identity of that material
depends on them. Keep representative PCR contacts and verified native
contacts distinguishable in visible reaction steps.

Checkpoint 2160 traced ATAC and RNA precursors through shared cleanup and into
separate assay and amplification inputs. The next batch should prioritize
declared same-stock PCR primers and reagent mixes, including reactions with
known contacts that are still shown only in reference panels. Check the
specific incoming material and any cited original before changing a PCR
geometry declaration. Carry unresolved material alongside the productive
class until a source describes a physical separation.

Checkpoint 2180 made several source-defined sample allocations and
post-reaction workups explicit before amplification. In the next batch,
prioritize visible molecular contacts within multistep amplification and
ligation workflows. Inspect the prior step's actual output, especially when
its product enters multiple reactions or when the model presents a final
library as the incoming template. Keep the fixture and native material
distinction explicit wherever the original lacks a complete sequence.

Checkpoint 2200 traced preparation through enzyme treatment, recovery and
subsequent reaction inputs in nascent-RNA and chromatin-contact workflows.
The next batch should prioritize junction-producing ligations and
circularizations where source-known strand polarity or a retained end can
be made visible. Follow directly delegated originals before assigning an
end or a historical kit component.

## Checkpoint 2360 and next round

Every one of the 839 current maintainer catalogue entries appears in a
molecular-transition round ledger. A ledger entry records the scope of a
pass. It does not establish that the remaining source or model obligations
are closed. The catalogue still has 334 disabled protocols.

The next round should prioritize fallback removal where an original and
the connected precursor can support it. A scan of protocol-owned modules
under `tools/` found direct calls to `PCRGeometry.unavailable` in 305
documented entries. Use those hits to locate the steps. A call count is
a triage signal and can include branches outside the visible route.

Start with scRICA-seq's linked TSS and TES PCR passes. Read the defining
Methods and Supplementary Data 2 together. Trace the upstream product
through each primer contact and into the next PCR. Only replace a fallback
where the evidence establishes the incoming material and the contact.
Review the disabled queue in parallel when records identify a concrete
original to retrieve or an assembly gap that can be resolved from
sources already in hand. Record the exact remaining obligation for
each affected reaction.

Checkpoint 2380 resolved four verified later PCR contacts in scRICA-seq.
It also found several cases where source-positive preparation could be recovered
while native contacts remained open. In the next batch, trace source-described
reaction mixtures across extension and cycling before replacing any PCR
fallback. Prioritize cases where a source identifies a shared stock or native
precursor. Record conditional contacts separately where the substrate remains open.

Checkpoint 2400 tracked co-present primers across several initial holds and
subsequent cycles. For the next batch, also check whether a graph reuses a
reagent across separately assembled reactions. GenIE-ATAC is the first
example. Review citation-dependent indexing geometry against the cited
original and record access limits before considering public reads.

Methyl-ATAC now uses the same two primer inputs across representative
first copies and subsequent cycling. For each single-copy geometry, the
verifier requires exactly one structural oligo to match the declared
primer. It checks the resulting product while allowing other structural
oligos to be present in that reaction. Keep evidence for those co-present
oligos and their stock provenance local to the protocol.

Checkpoint 2420 applied the shared-primer model to the first-copy graphs
and corrected several intervening purification steps. Continue with
remaining within-reaction allocation views where the defining or directly
delegated sources establish a shared stock. Prioritize reactions that
currently render the wrong molecule as the initial substrate.

For the batch after checkpoint 2420, check that an unavailable geometry
still points to the material entering the reaction. Where the source
specifies an opening extension or an analytical cleanup, trace the
physical handoff and the assembled mixture even if exact native primer
contacts remain open.

Checkpoint 2440 made analytical PCR paths explicit where they feed a
production decision or a separate QC readout. Continue with the remaining
fallbacks that use an output or incomplete reference as the reaction
input. Prefer source-described physical partitions and typed operations
when the molecular evidence supports them. Track unread supplements and
cited predecessors before considering public reads.

For the batch after checkpoint 2440, inspect empty PCR template views
and generic kit transitions. When a cited original supplies the route
or a contemporary manual supports a clearly qualified reference, carry
the known substrate topology into PCR. Keep study-specific revisions,
orders and junctions open wherever the evidence leaves them unassigned.

Checkpoint 2460 reviews 20 preparations. Reuse an incoming molecular view
when its known features survive a workup. Keep a conditional reference
local when the recovered class or substrate register is still unresolved.
For the next batch, look for source-positive operations hidden within a
shared reaction mix, and distinguish chemical conversion from later
physical recovery in the graph.

Checkpoint 2480 reviews 20 preparations. Several source-described washes,
incubations and recovery steps previously shared one graph node. In the next
batch, check adapter attachment and post-digest preparation for the same
problem. Carry known strand and end geometry across physical workup and
record which co-present components contribute to each chemical operation.

Checkpoint 2500 reviews 20 preparations. Where reactions run on the whole
mixture, trace the co-present products through subsequent steps until the
source specifies a physical workup. Record the workup without assigning
species-specific recovery. For the next batch, look for the same omissions in
delegated finishing protocols, including primer mixes, independent analytical
aliquots, and pooling or recovery before sequencing.

Checkpoint 2520 reviews 20 preparations. The batch made diagnostic PCR
decisions, primer carryover and delegated recovery steps explicit. For the
next batch, check remaining transitions where a reagent already present in
one mixture is depicted as a new addition. Where the source identifies a
qualifying kit-family route, show its supported physical operations and
retain the unresolved historical reagent and study-specific assignments.

Checkpoint 2540 reviews 20 preparations. Trace the effect of primer
carryover and nonproductive material through actual reaction mixtures.
For the next batch, inspect remaining two-pass recoveries and routes that
implicitly equate cleavage, failure to prime, or failure to amplify with
physical rejection. Preserve the recovered state when its known molecular
geometry is unchanged. Record source limits on species-specific recovery.

### Checkpoint 2680 source and publication follow-up

The catalogue has 839 directories with at least one audit-ledger entry.
Its current statuses are 468 documented, 33 construct, 4 assay and 334
disabled. The source-review validator reports 21 reviewed, 1 accepted
missing, 467 in progress, 348 blocked and 2 pending. These are source-review
statuses across the whole catalogue. They do not measure publication
eligibility or count completed repairs.

Start the next batch with disabled protocols that have an available original
in the open-source report, prioritizing delegated procedures and supplements
likely to resolve a molecular input or reaction. At this checkpoint, 49
disabled protocols have at least one such original. Use
`python3 tools/audit_protocol_sources.py --open-sources` to refresh the queue.
Review candidate rows for procedural relevance before assigning them. For
each attempted restoration, check the normal site gate and record any
remaining blocker. In parallel, use the presentation audit on the current
assembled site to identify public workflows that still hide a molecular
transition. Count repeated protocol visits once per push batch and track
source closure separately from graph or rendering changes.

### Checkpoint 2700 source priorities

The refreshed open-source report identifies 46 disabled protocols with at
least one available original still to review. Some rows describe duplicate
exports. Verify their identity and prioritize distinct sources that can resolve
a visible reaction, a study-specific oligo assignment, or a delegated-method
obligation. For each candidate, check whether a supported pathway can pass the
normal publication criteria. Keep the specific remaining blocker when a private
repair improves only part of the schematic. In parallel, continue using the
presentation inventory to find unresolved public steps.

### Checkpoint 2720 source priorities

Prioritize disabled protocols where a distinct original can resolve the native
substrate at an open step. Use a published or historical source to check exact
oligo orders and named kit variants before extending a conditional view. For
commercial kits, represent supported shared chemistry in the local graph and
record separately which study-specific choices still need evidence. Use the
presentation inventory to continue addressing opaque public operations when a
published or delegated method specifies their physical order.

### Checkpoint 2740 source priorities

In public workflows with unresolved PCR geometry, inspect whether the source
already fixes an earlier product, such as a copied adapter interval, a splinted
ligation junction, or a retained workup fraction. Carry each supported interval
into the subsequent precursor before reviewing its primer contacts. Keep
delegated guide settings and study assignments distinct in the graph and ledger.
Continue reviewing disabled routes where a separate original can resolve the
native reaction or give a specific publication blocker.

### Checkpoint 2760 source priorities

Prioritize source material that can resolve a concrete publication blocker.
Record the distinction between an unread method original, a duplicate export
and an analysis-only workbook. A published read reference may establish a
local adapter interval while leaving the full ordered reagent or its terminal
chemistry open. Show that interval in its actual read orientation and retain
the source limits on molecular use. For public workflows, prioritize remaining
reactions where a carried component appears as a fresh supply or a recovered
fraction bypasses a source-described preparation step.

### Checkpoint 2780 source priorities

Prioritize source-known contacts that can be computed through successive
copies on the actual precursor. Verify the resulting product against the
model's declared sequencing library before replacing unavailable geometry.
For workup steps, trace discarded and retained fractions through their actual
physical separations, including when a primer, opposite strand or digestion
product remains in the same tube. Keep the pending original and its concrete
publication blocker on each disabled entry.

### Checkpoint 2800 source priorities

When a primer adds a new 5′ tail, preserve that single-stranded interval
until a checked extension copies it. Verify the resulting duplex before
using it to establish paired PCR geometry. Keep guide-based kit geometry
qualified when the historical study stock and native contacts remain open.

Review physical recoveries where the source identifies a retained liquid,
pellet, or bead-bound stock. Follow the actual fraction through subsequent
aliquoting and cleanup. The current source report lists 41 disabled entries
with at least one original marked available and open. Check document identity
and procedural relevance before assigning these sources, then look for
sequence and endpoint evidence before changing publication status.

### Checkpoint 2820 source priorities

Prioritize physical identities through release, recovery and pooling.
Keep two source-described reactions separate even when their molecular
products share the same sequence schematic. Identify the fraction that
each next step receives and preserve unknown carryover through the first
documented separation. For kit-based steps, distinguish the guide’s
stated operation from a study-specific assignment of the historical stock.

For disabled previews with usable sequence evidence, identify the
publication gate failures on the existing graph before revisiting sources.
Keep partially resolved contacts in the underlying molecular context and
carry concrete acquisition blockers in the source review.

### Checkpoint 2840 source priorities

Start with the remaining fallback uses in TruePrime single-cell and
Stereo-seq. Review DAb-seq in place of the deferred Meta3C source scope.
Compare each transition with the relevant original
methods and carry source-described intermediates through to the next
reaction. Retain the source limit where the exact precursor or contact is
unknown.

The latest local presentation scan also surfaced TCP-seq, DAb-seq, ExSeq,
SiC-seq and TT-seq. Use these rankings to find reactions whose source
supports a stronger molecular depiction. Rebuild a page before using the
scan to judge whether a particular repair improved it.

### Checkpoint 2860 source priorities

Prioritize remaining opaque handoffs in SLAM-seq, FragSeq and GAM.
For each one, distinguish an unresolved molecular contact from a
source-described physical operation that can be represented now.
Revisit disabled entries with available originals in parallel, starting
with a source that bears directly on the missing sequence or endpoint.
The source registry still lists 41 such disabled entries. An available
file is a lead to inspect, and its relevance must be established from
the original.

### Checkpoint 2880 source priorities

Prioritize disabled entries that already show sequence in a visible
reaction and have a concrete remaining source obligation. Use the
original to test whether that obligation concerns the actual preparation
route. For public workflows with unresolved contacts, distinguish the
physical library transfer from the unassigned molecular geometry. Continue
logging both the evidence checked and the exact boundary left open.

### Checkpoint 2900 source priorities

Prioritize gaps that still block publication in disabled previews
that pass the visible-sequence check. Begin with the exact source item
reported by the graph and confirm whether it is an unread original,
an unresolved molecular claim, or a coverage entry that can be justified
from the originals already read. Verify the complete selected route
before changing catalogue status. Keep available but unrelated documents
out of the evidence for that route.

### Checkpoint 2920 source priorities

The transition ledgers cover all 839 current catalogue entries. A ledger
entry shows that a pass was recorded. Publication and source-review
status still require separate evidence.

Start with available originals that can answer a specific question for a
disabled route. Compare that question with the graph's publication
diagnostics before inspecting a document, since the source inventory also
contains alternate copies and supplements for unrelated experiments.
Give priority to a review that can resolve a source obligation or verify
an end-to-end route. Continue reviewing public workflows with unresolved
contacts alongside the disabled previews.

### Checkpoint 2940 source priorities

The latest reviews closed individual procedural and verifier obligations
while leaving several study-specific contacts unresolved. Prioritize a
visible reaction where an original can verify an incoming substrate
and its outgoing product, or establish that a delegated operation can
be split into checked stages. Record conditional vendor comparisons at
the corresponding reaction and preserve the unresolved native geometry.

### Checkpoint 2960 source priorities

Start with documented layouts that still collapse a physical handoff
or assign a molecular product from a reference sequence alone. Trace
the selected material through the original procedure and verify the
rendered reaction as well as the graph. For disabled protocols, look
first for an original that can resolve a named verifier issue, and
record which parts still prevent publication.

### Checkpoint 2980 source priorities

Follow the retained molecular state through each conversion and
cleanup in the selected route. Prioritize a verified primer contact
or an adapter-ready end that can replace an opaque molecular boundary.
Where the source establishes only a physical workup, show which
fraction continues and preserve the uncertainty about its composition.
Keep assay samples separate from production stocks.

### Checkpoint 3000 source priorities

Review disabled DNA-conversion workflows whose published methods or
direct procedural references can establish the first adapter or primer
contact. Start with the graph's named publication obligation and
locate the exact source section that could resolve it. Where an
original supports a product class or a retained strand but leaves the
study-specific junction open, show that evidence and keep the open
boundary visible.

### Checkpoint 3020 source priorities

Prioritize disabled schematics that still fail the visible-sequence gate and
have a named primary sequence table, exact kit revision, or directly cited
predecessor to inspect. Start with the missing molecular handoff that blocks
publication. Verify the source sequence in its original and compute its
contact on the correct incoming material before placing it in a reaction.
Record the concrete unresolved requirement when the sequence belongs to an
assay-only route or the study's use of the candidate cannot be established.

### Checkpoint 3040 source priorities

Prioritize disabled RNA preparations with cached published supplements
whose source checklists still have a relevant unread item. Read the
original reaction figure or ordered oligo table before assigning a
contact. Where the source establishes the adapter, trace it from the
ligation-ready substrate into the retained product and the next
primer-binding step. Keep native run assignments open where the original
supports only a conditional contact, and carry the precise blocker into
the next pass.

### Checkpoint 3060 source priorities

Prioritize incomplete protocols where the open source checklist identifies
a specific accessible original that may resolve an endpoint, primer
contact, or workup. Include documented protocols with pending source
evidence and disabled protocols with a plausible route to publication.
Prefer work that closes a named verifier requirement. Recheck that
conditional diagrams remain tied to the exact reference edition and
that library status follows the physical material through acquisition.

### Checkpoint 3080 source priorities

Prioritize disabled entries with an accessible defining original and
a source-evidenced path toward satisfying a publication requirement.
Identify the smallest missing connection in each selected physical
workflow, then work through its defining figure, methods, or listed
ordered oligos. Verify the repaired path and the visible-sequence gate
together. Record any remaining gate using the actual unresolved source
or physical assignment.

### Checkpoint 3100 source priorities

Prioritize disabled entries with visible sequence in a private reaction
and a named publication blocker. Work on the actual blocked contact,
junction, acquisition, or unread procedural original before adding
more detail elsewhere. When a named original is already cached, check
its identity and the precise methods or table supporting the claim.
Record whether the fix closes the publication blocker. If it only
narrows the blocker, keep the protocol disabled and name the next
source or assignment needed.

### Checkpoint 3120 source priorities

Prioritize source reviews that can settle an adapter junction, primer
contact, or missing procedural dependency. Start with protocols whose
defining article and supplements are accessible and identify the remaining
requirement before changing the graph. Use conditional references to
test a proposed contact, then carry it into the main reaction only when
the study source supports that assignment. For each disabled entry,
check the publication gates after repair and record the precise reason
for keeping it disabled if a required gate still fails.

### Checkpoint 3140 source priorities

Each of the 839 current catalogue entries appears in a transition audit
ledger. A ledger entry records a pass at a defined scope. Start this round
with disabled entries whose cached originals support a plausible repair
of their remaining publication gate. Read the actual verifier output and
source checklist together, and distinguish an unrecorded procedural
dependency from a modelling or presentation error. Repair and rerun the
gate. Promote only after the normal schematic and catalogue checks pass.
Keep other disabled and published entries in the rolling audit.

### Checkpoint 3160 source priorities

Prioritize two kinds of repair from checkpoint 3140: a disabled
protocol with one specific, source-resolvable publication blocker, and
a published protocol whose workflow still uses a generic operation or
an unavailable geometry despite specific evidence in the checked
original. For the latter, verify that the replacement operation covers
the same physical inputs and products and that the ordinary public
render still passes. For disabled entries, retain the exact blocker
when an accessible document establishes only a reference contact.

### Checkpoint 3180 source priorities

Prioritize remaining opaque steps that sit between two known molecular
states. Start with retained products entering a wash, PCR, or sequencing
handoff. Check the original for the order of operations and represent
the selected product and any physical rejects separately where supported.
For proprietary kits, apply period guides at the scope established by
the citing source and keep guide-only contacts conditional. Continue
checking disabled entries when an identified original can resolve their
publication blocker.

### Checkpoint 3200 source priorities

Prioritize source-named kit revisions and source-linked predecessors where
a single verified operation or contact could narrow a remaining fallback.
Check the cited revision before assigning a supplied reagent or primer
footprint. Show a guide-supported reference conditionally when the study's
specific stock or precursor is open. Keep source-access blockers and
remaining publication gates visible in the ledger, and continue auditing
independent entries while those dependencies remain open.

### Checkpoint 3220 source priorities

Prioritize disabled entries with a concrete publication blocker that can
be checked using a cached original or directly named guide. Record the
actual verifier failure and whether the repaired graph clears it. For
published entries, prioritize opaque joins and primer contacts where
the checked source provides a reaction component or a visible sequence
window. Record any public-read follow-up only after reviewing the
procedural citations for that specific library preparation.

### Checkpoint 3240 source priorities

Prioritize complete publication paths for disabled entries when the
remaining verifier findings can be answered from identified originals.
Check that the publication entry point renders a source-supported
sequence within a visible reaction and reaches the source-reported
endpoint. If a checked original supports recording only one part of a
larger unresolved preparation, record the remaining dependency and move
to another eligible entry. Use the same evidence standard when auditing
published graphs and keep product ratios outside verification.

### Checkpoint 3260 source priorities

Use the graph verifier to identify disabled entries with few remaining
obligations, then verify the visible-reaction sequence and source scope
independently. A graph may pass with an incomplete page or unresolved
procedural sources. Prioritize original-supported repairs that resolve
the whole publication path. For a held protocol, record the exact
document or molecular dependency so later rounds can follow it without
repeating the same bounded search.

### Checkpoint 3280 source priorities

Prioritize a missing original that can resolve a concrete obligation in
one or more protocols. Start from the exact document and version named
in the ledger or source review. Reuse an inspected original across
related protocols only where each defining source independently
supports its applicability. Recheck the public schematic, its visible
reaction sequence, and the catalogue entry before promotion. Where the
original leaves actual reagent or run assignments open, record that
limit and continue with other protocols.

### Checkpoint 3300 source priorities

Prioritize audits where an exact protocol revision, primer stock table, or
run record could close the remaining publication obligation. For each
candidate, identify the specific evidence that would close it before opening
the sources. When a companion protocol and a defining study print different
values, show both in the schematic and retain the value for the experiment
shown. If necessary original methods remain open, keep the entry disabled
and carry their exact locators into the next source review.

### Checkpoint 3320 source priorities

Prioritize source checks that could change a publication decision. The
previous checkpoint found sample-specific read layouts in public run
metadata for DNase Hi-C and ChIPmentation. Match the exact experimental
branch, sample and accession before using a run layout. Record the
source's read lengths and distinguish them from run metadata averages,
physical index cycles and downstream trimming. For disabled entries that
still lack visible sequence, start with the actual oligo order or verified
regional contact the reaction needs. Keep confirmed source discrepancies
and open geometry visible in the schematic.

### Checkpoint 3340 source priorities

For a read-layout blocker, trace the study branch through the named sample
and experiment to the individual archive run. GEO family SOFT and SRA
RunInfo can expose these links when an experiment landing page omits them.
Use a study's deposited read boundaries when available. RunInfo averages
corroborate a stated layout but can also differ from the reported instrument
acquisition. Preserve both records and leave physical cycles unassigned
when the available evidence cannot explain the difference. For sequence
blockers, prioritize exact, cited adapter or primer stock records that can
supply known bases in the actual visible reaction. Record unresolved
procedural originals before considering a public read analysis.

### Checkpoint 3360 source priorities

Prioritize open obligations where a retrieved defining supplement, exact
vendor stock or delegated original can turn a regional sequence into a
validated reaction state. Recheck both the graph and page verifier before
a publication change. Use matched run metadata for acquisition and
processing evidence while keeping physical adapter and primer assignments
tied to the methods or to appropriate read evidence after procedural
review. When a source guard flags an existing oligo, preserve the failure
in the ledger and seek the exact original behind the declaration.

### Checkpoint 3380 source priorities

Prioritize protocols that fail the visible-sequence gate and have a
specific source-backed route to repair. Use the source oligo guard to
check exact orders against defining and delegated originals. As the
CeU-seq follow-up showed, the defining Methods and a cited supplement
can independently establish the same order and the supplement can
provide the local text fixture. Continue checking native geometry and
publication obligations after transcription passes. In each remaining
source record, distinguish the exact original checked, the unreviewed
dependency and the evidence still needed to resolve it.

### Checkpoint 3400 source priorities

Prioritize remaining cases where a reagent shown as generic may have explicit
orders in a published supplement. Check the original table for paired orders,
modifications and sample assignments before selecting a reference. Use the
order evidence to establish the reagent's own structure independently of
whether the source establishes its occupied target or the final product.
Continue splitting physical selection from recovery when they give different
material inputs to downstream reactions.

### Checkpoint 3420 source priorities

Prioritize remaining opaque handoffs where the defining or delegated original
names the recovered fraction or a decision passed to production. Distinguish
reagent contributors that share a stock from physical transfers and analytical
inputs. Where two source-backed routes exist, verify both routes through the
next material consumer and leave study-specific branch allocation explicit
when it remains unresolved.

### Checkpoint 3440 source priorities

Prioritize remaining opaque handoffs at final acquisition and independent
analytical branches. Inspect defining methods and matched run metadata for
physical acquisition. Keep raw cycle counts distinct from downstream tag
lengths, and keep published read roles distinct from inferred primer
placement. Record kit-derived preparation separately when the study does
not identify the exact revision.

### Checkpoint 3460 source priorities

Prioritize pooled library workflows where the original describes the
allocation, concentration estimate or size profile used to choose the
sequencing input. Model measurement results as conditions where the source
identifies a production decision, and retain separate analytical material
when only QC is documented. In comparisons across protocol generations,
use the stated kit revision and keep unresolved run settings explicit.

### Checkpoint 3480 source priorities

Prioritize unfinished branches with an opaque pooling, bead-recovery or
instrument handoff. Compare the declared molecular inputs against the
matched article or guide, and take any older or newer guide as a qualified
reference until the study's revision or branch is established. Confirm
public previews still show the sequence-bearing reaction and preserve
known discrepancies on every affected page.

### Checkpoint 3500 source priorities

Prioritize remaining cases where a verified upstream reagent or recovered
molecule is represented as a fresh supply at the next step. Preserve
physical allocation, companion fractions and the distinction between the
main published route and a delegated alternative. Check both the graph
and the rendered handoff for each supported correction.

### Checkpoint 3520 source priorities

Prioritize disabled entries with a verified single publication finding or
an original now reachable through an independent archive. Check the original
section against the recorded blocker before changing the graph. Use direct
publication validation and visible-reaction checks to decide whether the
supported repair is sufficient for restoration. Record exact remaining
requirements when another original or molecular relation is still open.

### Checkpoint 3540 source priorities

Start with disabled graphs that already show sequence in a visible
reaction and have a single remaining publication finding. Use the
finding to name the original or molecular relation that would resolve it.
If the original is still inaccessible, record the access outcome and
move to another case with a reachable original. Continue correcting
physical handoffs where the checked source establishes a missing
transition. Re-run the publication gate after each candidate repair.

### Checkpoint 3560 source priorities

A single verifier finding can cover several missing sources or
molecular relations. Prioritize a specific unresolved dependency with
a reachable original, such as a named attachment, a kit revision or
a documented precursor. Check the original and the graph together
before deciding whether the finding is resolved. Revisit inaccessible
sources when there is a new retrieval route or original locator.

### Checkpoint 3580 source priorities

Prioritize remaining cases where a specific procedural original or a
matching run record can settle a disputed model boundary. For acquisition
checks, match the sample and named preparation before assigning a read
layout. Record deposited read lengths separately from instrument cycle
counts and preserve index and primer uncertainty when it remains.
Complete the cited NGS methods review before attempting read analysis.

### Checkpoint 3600 source priorities

Generate the open-source inventory and prioritize available supplements
and directly cited procedural documents for disabled protocols. Select
the document and section that could resolve a named blocker. Inspect
rendered tables or figures where the text extraction omits evidence.
For a source held outside the current round cap, record the exact
follow-up target. Re-run both graph and visible-sequence publication
checks after a repair.

### Checkpoint 3620 source priorities

Prioritize available original documents that can settle a specific
primer, adapter or inter-step transfer. Check each local manifest
against the original locator and type before treating a cached entry
as readable, especially when it is marked duplicate. Where an order
and a candidate precursor disagree, show the computed contact and
the unmatched positions, then keep the native operation open unless
another checked source resolves it.

### Checkpoint 3640 source priorities

Prioritize source reviews with a named supplement, protocol version or
kit document that could resolve a specific missing sequence or junction.
When a related method establishes a local contact, verify the pairing and
label the reference in the diagram. Keep the study stock and any downstream
steps open until their own evidence supports them. Record failed retrieval
routes and the original's identity so the next round can try a new route.

### Checkpoint 3660 source priorities

Generate the open-source inventory with `tools/audit_protocol_sources.py
--open-sources`. Start with disabled preparations where an available
original can close a required source item or supply a sequence for a
specific reaction. Check restored candidates against the normal publication
and visible-sequence gates. Advance the source checklist as each original
is read, and leave the exact blocker in the ledger when the evidence
supports only a local repair.

### Checkpoint 3680 source priorities

Prioritize disabled protocols where the open identifier points to a single
specific original or delegated instruction that could establish a visible
reaction sequence. Use supplementary analysis files to settle checklist
scope when they are part of the same capped review. Record the blocking
reagent, sequence, or version explicitly when a source only establishes
the reaction order. Recheck the public build only after the remaining
source obligations and visible sequence are supported.

### Checkpoint 3700 source priorities

Prioritize accessible originals that can close an outstanding molecular or
publication blocker. For a known primer visible in an indexed copy, record
the verified order and the local retrieval outcome separately. Carry
unverified physical junctions and study-specific index assignments forward
as explicit blockers. Choose a new source target when the prior route has
already been checked.

### Checkpoint 3720 source priorities

Prioritize protocols whose graph verifier names one remaining obligation
and whose source review identifies a retrieval route that can address it.
Use directly named historical kit documentation to check that the study's
substrate, selected reagents and product are compatible. Record any checked
contact at its reaction and rerun the standard graph and visible-sequence
gates together. Preserve uncertainty when only a comparator is available.

### Checkpoint 3740 source priorities

Prioritize publication blockers that can be resolved from a new procedural
source route. For multiple reactions drawn from a single master mix,
follow the physical allocation and keep the reagent contributions tied to
their source stock. For an inferred adapter join, keep the checked
junction at the reaction and trace it through recovery where supported.
Use the publication gates to decide release after verifying each
remaining source obligation.

### Checkpoint 3760 source priorities

Prioritize gaps where a defining oligo table and an independent figure or
procedural original can jointly establish a molecular transition. Compute
the junction from the actual strand orders and account for each required
reagent or precursor in the reaction. Use acquisition metadata to ground
run identity and layout. Leave instrument cycles and primer occupancy open
when the available record only supplies deposited lengths.

### Checkpoint 3780 source priorities

Prioritize native precursor gaps that can be resolved by a directly cited
procedure or a source-verified local contact. Trace a resolved molecular
state through the physical recovery and next reaction, and route analytical
measurements to the production decisions that use them. Keep conditional
references qualified until the actual study stock or occupied site is
supported.

### Checkpoint 3800 source priorities

Prioritize gaps where a cited original can settle an occupied primer site
or change publication status. Use explicit fractions where the source
names parallel size classes or aliquots and carry each selected fraction
into its actual recovery. Distinguish analytical assay reagents and
readouts from production reagents. Keep comparator-only stock
identifications qualified at the reaction that uses them.

### Checkpoint 3820 source priorities

Prioritize source guards still failing on a named original. Check
alternate authenticated copies of the cited revision and distinguish a
retrieval failure from an actual transcription error. Match any
sample-specific index to the defining oligo orders before drawing it,
and keep unresolved instrument primer contacts open.

### Checkpoint 3840 source priorities

Prioritize authenticated copies of defining originals and review records
that still point to an older accepted manuscript. Separate each verified
publication obligation from the remaining molecular gap. For a PCR
comparator, check successive strand contacts at the reaction and carry
opened adapter geometry through the physical recovery. Look for actual
source evidence before extending the comparison to the native library.

### Checkpoint 3860 source priorities

Prioritize remaining cases with a separately identified version of record
or an exact vendor component number. Carry verified primer and adapter
intervals into their reaction views while retaining the source scope
of each comparison. Where a study identifies a kit family, distinguish
its actual stock boundaries from reagent-role bookkeeping.

### Checkpoint 3880 source priorities

Prioritize source-defined analytical contacts and physical handoffs that
remain implicit in the reaction graph. Where a primer or adapter family
is shared between versions, compare the exact order and occupied interval
before inheriting it. Prefer opening a fresh protocol when a repeatedly
reviewed publication gap still depends on the same inaccessible original.

### Checkpoint 3900 source priorities

Prioritize fresh candidates with an available source that can resolve a
named library or reagent handoff. Keep the physical assay aliquot and
the decision it supports explicit in the graph. Use archive metadata
to establish only the sample, instrument and deposited layout it covers.

### Checkpoint 3920 source priorities

Prioritize source-backed fixes to unexplained input and output boundaries.
Keep operations from differing editions on their own lanes. For published
libraries with specified read roles or physical workup, preserve those
declarations in the graph and rerun publication checks.

### Checkpoint 3940 source priorities

Prioritize disabled entries with a concrete path to a visible sequence or
a verifiable reaction boundary. Start with the defining and delegated
methods and inspect the original table or figure when its text extraction
drops sequence content. Record the unresolved source or graph obligation
for each remaining gate. Use repeat visits where new evidence can change
a publication decision or resolve a molecular claim.

### Checkpoint 3960 source priorities

Prioritize reopening identifiable missing originals and distinguishing a
source-proven strand from a conditional historical kit reference. Where
the first relevant source is known but inaccessible, record attempted
routes and concentrate the same batch on other entries with available
evidence. Retain the disabled status until the graph and rendered page
both pass publication.

### Checkpoint 3980 source priorities

Prioritize historical references that can close a specific verification
gap. When a vendor prints variable oligo frameworks and member tables
separately, verify the joined order against the original components.
Record source recovery separately from unresolved study assignment and
publication eligibility. Recover the cited revisions and supplements
before attempting to use public read data.

### Checkpoint 4000 source priorities

Prioritize source material that can resolve a named outstanding gate.
For graphs already passing structural checks, inspect the rendered
sequence step and the actual source obligation before considering
publication. A conditional reference should name the selected precursor,
the check it supports and the remaining native assignment.

### Checkpoint 4020 source priorities

Prioritize protocols with a known unread document that can settle the
specific sequence or precursor named by the publication verifier.
Record which inspected section resolves that issue. For visible-sequence
failures, inspect the reaction output as well as primer and final-library
panels to tell a missing source fact from a rendering omission.

### Checkpoint 4040 source priorities

Prioritize unavailable supplemental oligo inventories and historical
protocols that can be retrieved through a named original or stable
mirror. Compare the exact study revision before carrying a sequence
into a reaction. For available documents with unread figures or tables,
inspect that content before revisiting generic preparation details.

### Checkpoint 4060 source priorities

When a Methods table citation and a publisher attachment disagree in
numbering, check the defining PII, reagent names, intended reactions,
and the exact workbook rows. Record the discrepancy and the evidence
for each assignment. Revisit the MAZTER-seq no-IP route to verify
ordered primer extensions from its newly identified oligos and keep
study-specific run assignments open until supported. For other
disabled protocols, prioritize supplements that settle a named
publication gate.

### Checkpoint 4080 source priorities

Prioritize disabled entries with a verified selected PCR product or
only a few remaining publication findings. Match the delegated source
revision and relevant sample run before assigning endpoint primer or
index details. If a cited supplement delegates its oligo orders to a
separate workbook, check the owning repository's attachment list and
record both originals. Preserve conditional primer contacts when the
study's loaded primer stock remains open.

### Checkpoint 4100 source priorities

When a matched SRA experiment has per-mate run statistics, record
them separately from total deposited bases per spot and instrument
cycle settings. Use them to constrain read layout while keeping
sample indices and loaded primer orders open until established.
For other disabled protocols, rank the specific remaining source
obligations and prioritize those with retrievable original tables
or procedural supplements.

### Checkpoint 4120 source priorities

Check companion studies for explicit reuse of the defining study's
samples or libraries. A reused library can establish applicable run
evidence when the source identifies the original sample and acquisition.
Use secondary descriptions to explain documented read ordering and
molecular reference distances while preserving gaps in the original
program and stock assignments.

### Checkpoint 4140 source priorities

Prioritize readout blockers where the known library and primer orders
can support a check of the first observed molecular feature. Keep
extension offsets, deposited read lengths and instrument cycles
distinct. Use dated vendor manuals to reconstruct reference
architectures, and record the evidence that would be needed to assign
a specific study lot or index member.

### Checkpoint 4160 source priorities

Prioritize remaining opaque reaction steps when an original names the
operation and an inspected reagent reference can establish the local
product geometry. Carry that geometry through recovery and into the
next reaction. Preserve uncertainty about historical lots and native
populations. For archived sequencing, verify per-run RNA or DNA sample
identity and distinguish deposited read lengths from instrument cycles.

### Checkpoint 4180 source priorities

Prioritize direct `MAGIC` calls with supported reaction names and local
product geometry. Check whether each call is reached by the selected
published or private route. Give preference to public protocols whose
displayed workflow still hides an experimentally defined reaction.
A direct-call scan also finds disabled protocols and construct-only
entries. Apply the same source checks to those and record where an
opaque boundary remains justified.

### Checkpoint 4200 source priorities

Prioritize public opaque library-finishing steps with an explicit reference to
a named protocol route or a versioned guide. Check the original named section
and the study's local substitutions before using a reference intermediate.
Separate disclosed reagent composition from uncertain study-specific geometry.
When the evidence supports an individual reaction inside a larger fallback,
show that reaction and keep the remaining boundary specific.

### Checkpoint 4220 source priorities

Keep the public finishing queue moving and reserve a parallel lane for
disabled entries whose recorded procedural originals are already read.
Inspect the unresolved publication gate and the recorded oligo evidence
before choosing an edit. Favor a verified sequence that can be shown at
the reaction where it participates, with any native kit geometry still
qualified. A complete recorded checklist does not establish that the
checklist contains every procedural original. Recheck that scope before
closing an audit or starting a public-read analysis.

### Checkpoint 4240 source priorities

Prioritize disabled entries with a recent preview that passes the visible
sequence check and has a small set of explicit graph publication blockers.
For each blocker, identify the procedural claim and check the matching
original. Account for a source item only after the graph shows the supported
reaction or explicitly narrows the represented route with source evidence.
Keep a record of both publication gates. A newly modelled handoff or an
inferred vendor comparator alone does not settle a historical kit identity.

### Checkpoint 4260 source priorities

Prioritize publication blockers that already name a retrievable original,
especially an exact kit revision or an identified methods supplement.
Verify the printed document identity and applicable section before
modelling an inherited operation. Keep the public fallback lane focused on
reactions where new evidence can establish a substrate, a local contact
or a physical product. A verified sequencing handoff can clarify a route
while leaving the unresolved molecular step open.

### Checkpoint 4280 source priorities

Use the rendered presentation audit alongside the direct fallback scan.
The current built-page ranking surfaces public analytical workflows
including ARM-seq, POINT, ChOR-seq and Smart-3SEQ. For each selected page,
check whether a visible reaction omits a source-established molecule,
junction or change in topology. When the reaction graph already contains
that evidence, correct its presentation at that step. Continue the
exact-original lane for disabled entries where retrieval or review can
resolve a specific publication blocker.

### Checkpoint 4300 source priorities

Prioritize continuity between a source-supported intermediate and the
next visible reaction. Check that the reacting material is the same
precursor the preceding step produced, including the relevant strand
orientation, end structure or independent molecular contributors. Keep
the immediate precursor in the geometry declaration. Carry the selected
region through physical recovery and allocation where those operations
leave it unchanged. Keep following exact originals for disabled entries.

### Checkpoint 4320 source priorities

Inspect regional and single-contact PCR declarations in public analytical
graphs, including CAGEscan, FICC-seq and scM&T-seq. Compare each geometry
template with the incoming material after copying and recovery. If source
evidence supports the contact on a representative native product, carry
that representation from its producing step into PCR. Keep a contact
that is supported only on a vendor or predecessor example in a
conditional reference view. Continue the exact-original lane separately.

### Checkpoint 4340 source priorities

Prioritize source-supported contacts at partially paired ends and on
single-stranded first copies. For a forked or partially paired precursor,
derive any local duplex check from the paired interval of the represented
incoming molecule. Leave the unmatched arms visible. For a contact
created by the first copy, show the later binding on that daughter or a
qualified reference view. Continue the disabled-source lane and keep
unresolved examples out of the public catalogue.

### Checkpoint 4360 source priorities

Prioritize public reactions that obtain their second primer site from
a founding copy. Follow the first strand through cleanup into the
correct founding primer, then show where the other primer can bind.
Keep all first-copy steps within the same experimental PCR when the
source describes one cycling reaction. Track stock contributions through
source-described priming and heating steps. Keep the disabled-source
lane focused on exact originals and record the precise remaining gate.

### Checkpoint 4380 source priorities

Prioritize source-supported corrections that connect a PCR geometry
declaration to its incoming material and its derived product. Check
that sample indexes and molecular identifiers survive the first copies.
For disabled entries with repeated access blockers, choose directly
named originals with a concrete new retrieval lead before repeating an
access attempt. Give priority to evidence that could clear an actual
publication gate.
Run the normal builders and focused suites for any other protocol
that imports a changed molecular-state helper. Preserve that caller’s
source scope and input/output contract.

### Checkpoint 4400 source priorities

Check whether exact PCR product claims preserve the position and identity of
each structured sample index, cell barcode and UMI supplied by a primer
or retained template interval. The current shared relation checks base
strings. Use existing product declarations to identify where a stronger
claim can be enforced and where an index assignment needs source review.
Check the failing chemistry diagnostics against the previous revision
before assigning regressions. For blocked protocols, prefer newly accessible
historical manuals, oligo tables or source versions with a direct route to
the outstanding publication requirement.

### Checkpoint 4420 source priorities

Prioritize public workflows with repeated unavailable PCR or adapter
geometry for which the source prints a primer, retained barcode, or end
chemistry already present in the immediate precursor. Check the actual
reaction material before assigning a local contact or extending a reference
to the entire product. Apply the exact product relation when the two
primer polymers, precursor, and intended product can all be compared.
Retain separate evidence for library eligibility and physical carryover.
For disabled workflows with one outstanding publication blocker, prioritize
a named source and specific section that could resolve it.

### Checkpoint 4440 source priorities

Prioritize typed precursor states that already carry a barcode, UMI,
adapter end, or another feature supported by an inspected original.
Follow those features through workup into the first typed reaction that
can verify a contact, and then into the product when both primer arms
are supported. Record whether each contact is on the physical precursor
or on a conditional exemplar. Give disabled workflows priority when a
named accessible original can settle their outstanding publication blocker.

The ledger covers all 839 catalogue directories at least once. This
measures triage coverage. Use the latest recorded evidence and unresolved
verifier claims when choosing the next repair.

### Checkpoint 4460 source priorities

Start the disabled lane from the current `--open-sources` inventory. At
checkpoint 4440 it lists available originals for 20 disabled protocols.
For each candidate, identify which original and section could settle an
actual publication blocker before choosing the capped pass. Treat the
remaining entries as open until a reader has checked the original.

In public workflows, prioritize cases where a reagent stock and a
retained intermediate are already supported but the model loses an
identifier or makes the first product appear in one jump. Check the
source-defined order through workup and each supported primer contact.

### Checkpoint 4480 source priorities

Prioritize source-supported intermediate classes whose displayed sequence
or identifiers vanish during cleanup, pooling, or loading. Follow each
class from the actual producer and retain its scope through the physical
workup. When initial PCR copies are shown as separate reactions, keep
them within the documented amplification program and distinguish a new
single strand from the paired reference it can later produce. In the
disabled lane, keep the exact historical kit, ordered oligo, or missing
source section tied to the publication blocker.

### Checkpoint 4500 source priorities

Prioritize supported retained fractions whose displayed identifiers or end
geometry are lost between a source-described preparation step and its
sequencing submission. Preserve the actual source sample and read roles
when a study acquires several mates or takes a separate QC aliquot.
For short-product assays, check the source primer family and local contact
for each native product class before assigning an entire PCR endpoint.
Continue following directly cited originals needed to clear specific
disabled-protocol publication blockers.

### Checkpoint 4520 source priorities

Prioritize workflows where the defining source specifies a sequencing
submission or PCR reaction but the model ends with a preparation or
substitutes a generic product. Follow the actual retained material into
that step. Preserve supported identifier and strand geometry throughout,
and record a primer contact or product relation only within its checked
scope. For disabled protocols, prefer a specifically identified source
whose inspection can resolve the recorded blocker.

### Checkpoint 4540 source priorities

Prioritize source-described analytical and production branches that are
combined in the model. Trace the retained product through size selection,
quantification, or multiplexing into the actual run. Keep the primer
sequence and cycle program tied to the correct cited revision. If both
PCR contacts can be established on a selected precursor, check the
product relation there and retain its represented scope. In the disabled
lane, check the publication graph and visible reaction sequence separately
before proposing any status change.

### Checkpoint 4560 source priorities

Prioritize handoffs where the retained material changes physical form before
PCR or sequencing. Check the cited method and revision for the incoming
material, primer contacts, and run submission. When only a partial geometry
is supported, preserve the known ends and identify the unresolved contact or
junction. Record uninspected procedural references before considering public
reads, and keep disabled protocols out of publication until their source and
schematic requirements are met.

### Checkpoint 4580 source priorities

The transition ledgers now have at least one entry for all 839 catalogue
directories. The source-review validator still records 469 in progress, 346
blocked, and two pending. Use the open-source report to prioritize available
originals tied to a specific PCR, ligation, or acquisition gap. Update the
source-review record when an original is inspected so it leaves the queue.
Treat prior ledger coverage and source-review closure as separate checks.

### Checkpoint 4600 source priorities

Prioritize available originals that can constrain a visible molecular step or
a missing physical handoff. When the open file is a publisher duplicate, read
the specific section and update its disposition without counting it as
independent corroboration. When an original confirms the modeled branch,
record the checked scope and keep the existing graph. Check the actual kit,
revision, or cited predecessor before attempting to infer missing sequence
from public reads.

### Checkpoint 4620 source priorities

Prioritize remaining analytical protocols with a specific available original
that bears on the selected preparation. Where the source queue has no
available original, check named procedural references through the existing
fetch routes before revisiting generic fallback labels. A background citation
or analysis-only supplement should leave the chemistry graph untouched.
Record the inspected scope and the outstanding dependency so a later pass
can pick up at the next original.

### Checkpoint 4640 source priorities

Check library loading and custom sequencing primer stocks when the defining
methods distinguish them. Every supplied stock should have a role in the
modeled handoff or a documented fate. Pooling, loading and analytical QC
should preserve the identity of the contributing libraries. Look for an
explicit instrument, read layout or source-supported primer contact before
filling an acquisition gap. Keep unmatched historical kit versions open.

### Checkpoint 4660 source priorities

Prioritize source reviews that still report unavailable originals already
present in a DOI-matched cache. Check the original's identity and relevant
section before updating the record. Distinguish the paper's actual kit and
run from later vendor comparators. Where a preview's terminal changes, check
the rendered readout entry point as well as the graph and focused tests.

### Checkpoint 4680 source priorities

Prioritize original errata, source-matched supplements and cited methods
when they can resolve an existing schematic claim. Register an exact
recovery route when a verified original lives outside the protocol's source
bundle. Keep author manuscripts and final versions identified separately.
For graph-only protocols, record the remaining publication and rendering
requirements after the molecular checks.

### Checkpoint 4700 source priorities

Prioritize publication blockers that point to an identifiable original or
to a specific physical handoff. For source-only reviews, record whether
the original changes a particular claim and retain the current graph when
the new reading confirms it. If an entry has a molecular graph and no
schematic renderer, keep that gap visible in its review. Verify source and
sequence gates before proposing a catalogue status change.

### Checkpoint 4720 source priorities

Prioritize delegated library preparation where the defining method and
predecessor distinguish the inherited chemistry from the study's own
reagents or sequence assignments. Update the source record with the exact
scope of that inheritance. Where sources report a run but leave the read
mask open, preserve the known instrument and handoff without deriving
acquired cycles from primer widths or trimmed reads.

### Checkpoint 4740 source priorities

Prioritize disabled entries with a verified visible sequence and a named
remaining graph or source blocker. Identify the exact operation whose
inputs, product or fate need evidence. Prefer an original that can close
that gap over another read of an already checked summary. Verify the
physical path through the graph and the publication gates before a
catalogue status change.

### Checkpoint 4760 source priorities

Prioritize source-backed fixes to disabled graphs whose remaining problems
can be traced to a specific operation or a missing renderer. Record the
source version and exact evidence for each repair. If a sequence can be
verified in the original but the source guard cannot access the copy, fix
the retrieval record before treating the passage as automatically checked.
Keep the catalogue status tied to the graph and visible-sequence gates.

### Checkpoint 4780 source priorities

Prioritize existing library models with a supported source handoff missing
between retained material and acquisition. Cross-check the defining method
and the exact delegated preparation where it bears on that handoff. Keep
source-described analytical fractions separate from the retained material.
When the graph's sequencing terminal changes, verify the existing readout
and operation-order assertions against the updated path.

### Checkpoint 4800 source priorities

Prioritize source-matched reagent orders and native readout assignments
that can replace an existing placeholder or close a publication
dependency. Distinguish exact evidence from a vendor family reference and
record both where relevant. Close obsolete checklist rows when the matching
original is verified. For each disabled protocol, retain the specific
unresolved graph or source requirement after verification.

### Checkpoint 4820 source priorities

Prioritize existing library models with identified historical kit or
predecessor dependencies. Verify the selected study branch against the
matching edition. If exact originals are cached only under a related
protocol, recover the DOI-matched originals into the owning source bundle
so its transcription checks run. Record any intentionally conditional
stock or binding view alongside the evidence that supports it.

### Checkpoint 4840 source priorities

Prioritize methods with multiple physical outputs. Follow the documented
aliquot, reserve or assay branch through its next operation and give each
output its own disposition. Where guides specify similar procedures,
compare the exact editions before transferring an allocation or storage
claim. For disabled entries, check a concrete outstanding procedural
original and record which step it resolves or leaves open.

### Checkpoint 4860 source priorities

Prioritize source-supported analytical samples where the retained DNA or
cDNA has a separate terminal fate or continues to acquisition. When a
measurement explicitly determines the subsequent transfer, represent the
measurement as a dependency. Record the named assay and source scope
without extending its result to unmeasured material. In disabled
protocols, work from the latest concrete blocker and verify any proposed
repair against the specific preparation the source describes.

### Checkpoint 4880 source priorities

Prioritize reported comparison preparations that share a named stock with
the primary route. Locate the withdrawal relative to cleanup, strand
selection, and amplification before drawing a branch. If the source
reports only a comparison and its endpoint, show that evidence on the
existing reaction and carry the precise withdrawal point as open. Keep
later guide procedures scoped to the edition inspected.

Use one lane for source closure where the evidence checklist is short
and the originals are available. Inspect the entries that still lack an
independent pass, and review any reported procedural links before closing
the audit. Preserve the existing review status when the source review is
still incomplete.

### Checkpoint 4900 source priorities

Prioritize measured or selected aliquots whose purpose and source stage
are explicitly documented. Check that the retained stock and analytical
sample each have a visible fate. Where a single source uses conflicting
step markers and QC descriptions, identify both locations and keep the
precise handoff open until the route can be verified. Continue independent
source passes for a lane with short checklists and available originals.

### Checkpoint 4920 source priorities

Prioritize analytical PCRs whose primer stock is identified by product or
catalogue number. Look up the period manufacturer original. If it prints
both primers and the input library defines both binding sites, verify those
contacts and show the analytical PCR on its own aliquot. Keep calibrators
and production stock physically separate. Track unresolved manufacturer
revisions and distinguish a vendor's compatibility statement from a
study's report of the assay it performed.

### Checkpoint 4940 source priorities

Prioritize analytical assays with uncertain primer identity or library
termini. Check both the study's stock name and the applicable edition of
the manufacturer source. If only a primer target or a representative
precursor is established, show that evidence and leave the full reaction
open. For a verified stock and precursor, check both PCR contacts and
track the assay output separately from the retained production material.
A confirmed family can establish an invariant primer premix even when
the instrument-specific master mix is unassigned. Verify invariance
across the applicable configurations in the period manufacturer's
document. Keep SKU-dependent contents open. Continue one lane of
independent checks on short source lists.

### Checkpoint 4960 source priorities

Prioritize reaction gaps where a cited original or vendor edition names
the missing reagent component. Resolve the incoming molecular state
before declaring verified contacts. Apply the same scrutiny to analytical
samples and production stock. When adding an applicable original to an
already reviewed protocol, obtain an independent located pass for the new
source before retaining the reviewed status.

### Checkpoint 4980 source priorities

Prioritize source references that delegate a particular material stock
or library operation. Record what the study inherits and each stated
substitution. Keep manufacturer recipes and study-specific stocks
separate when their identity is unresolved. When a revision-addressed
URL returns a newer original, preserve the observed mismatch and check
a separately identifiable period publication or manufacturer protocol.

### Checkpoint 5000 source priorities

Prioritize delegated library branches with a verified selected kit and
published primer or adapter architecture. Use a representative molecule
only where the handoff is documented. When checking a derived amplicon,
preserve structured identifiers in both the primer tails and the retained
template interval. Keep study-specific index assignments and acquired
sequencing cycles open where the original preparation does not assign them.

The checkpoint 5000 coverage cross-check found at least one ledger entry
for every one of the 839 current catalogue entries. A ledger entry
records an audit visit. Use the source register to measure review
closure, and the publication verifier to measure schematic eligibility.

### Checkpoint 5020 source priorities

Prioritize product families where a paper, period vendor guide and cited
predecessor can distinguish the PCR master mix from primers or index
plates. Show disagreements on affected schematics and record the precise
source location for each claim. Validate representative PCR products only
when both primer sites and the retained identifier order agree. Keep the
master-mix SKU or physical acquisition recipe open where unresolved.

### Checkpoint 5040 source priorities

Start the next disabled-protocol pass from entries whose current register
shows every relevant original as read. There are 168 candidates under this
filter, including 131 with no separately recorded pending linked targets.
Use the existing blocker and the local publication verifiers to
choose entries where a repair can change eligibility, then confirm that
the recorded sources cover the affected step. Recheck the underlying
originals before re-enabling a protocol. For published entries, prioritize
source-backed corrections where physical production and analytical
aliquots currently share a path in the graph.

### Checkpoint 5060 source priorities

Rank disabled entries by the concrete remaining publication blockers.
Check both the graph and the rendered sequence requirement. For example,
purified-DNA TruePrime has a passing graph and still fails the visible
sequence requirement. A representative DNA sequence requires source
evidence. Give priority to entries with a named source obligation that
can be resolved, such as the study-era kit records for RNP-MaP, and log
the scope covered by each original before reconsidering eligibility.

### Checkpoint 5080 source priorities

Where a defining paper links its processing workflow, verify what that
workflow extracts from each read, including the stage at which trimming
occurs. Record a pinned revision and check applicability to the modeled
sample. Keep processed-read positions separate from raw cycles, physical
primer contacts and sample-sheet assignments. Continue to prioritize
disabled library graphs with a named source that can resolve a
publication blocker.

### Checkpoint 5100 source priorities

Follow recurring supplier kit obligations from the affected paper back
to the matching manual revision. Where provenance is conditional, use the
vendor example to identify the component and the scope of its chemistry.
Keep the study-specific branch open when the publication changes the
reagents, uses an unspecified kit revision, or skips the corresponding
step. When the source defines distinct kit branches, check that each
analytical withdrawal and production handoff follows the selected branch.

### Checkpoint 5120 source priorities

Prioritize source reviews where the listed relevant originals are read
and no structured pending targets are recorded. The checkpoint 5100
snapshot found 62 published entries with that shape and an in-progress
review. Check the notes, Methods and existing conclusions for delegated
originals still named in prose. For example, the CEL-seq conclusion
identifies an unreviewed detailed supplement despite an empty structured
pending list. Record confirmed source obligations explicitly, and close
a review only when the original checks, link dispositions and resulting
schematic support closure.

### Checkpoint 5140 source priorities

Continue the source closure pass with the next documented entries that
have substantiated defining-original and supplement checks. Resolve the
role of each cited original at the affected operation. PAIso-seq shows
how a verified separate validation branch can close a primary-library
source obligation. Treat a cited method as part of the production route
when it supplies the modeled operation, and record remaining reagent,
lot and run choices separately from unread originals.

### Checkpoint 5160 source priorities

Continue through the published reviews from the closure screen that the
recent batches have yet to cover. For reads derived from author code,
separate physical input coordinates from a constructed processing record
and show any disagreement with published prose. In parallel, prioritize
disabled protocols with an exact historical manual or predecessor that
can resolve a specific source gate. Retain the source identity and
version even when only a limited operation transfers to the local route.

### Checkpoint 5180 source priorities

Prioritize multi-branch native analytical protocols whose library and
identity workflows use overlapping kit names. Verify the exact reagent
version, selected branch, and origin of each identifier before sharing a
molecular reference. Follow a demonstrated transfer into the next
operation, and track its analytical withdrawals or branch-specific
cleanup. Continue to work through disabled entries with a concrete
original or geometry question that can change their publication status.

### Checkpoint 5200 source priorities

Prioritize cited originals that can resolve a specific missing sequence
or explain which library enters an assay or the sequencer. Treat a QC
allocation or a version-specific protocol exception as an explicit branch
where it affects the route shown. For disabled entries, check whether a
source-backed change would satisfy publication verification and record
the remaining gate if it would not.

### Checkpoint 5220 source priorities

Prioritize routes where a corrected model can connect a known precursor
to the next operation or a cited original can settle a publication gate.
Keep reference structures conditional when the study's selected member
is unknown. If an exact manual resolves the reusable operation, record
the inherited scope and keep any study-specific assignment open.

### Checkpoint 5240 source priorities

Prioritize documented routes with two located checks on most relevant
originals and a specific reason the linked-source review is still open.
Reconcile stale checklist entries against the documents already verified,
then inspect the named remaining originals. Close only the scoped review
whose outstanding dependencies and source claims have been resolved.
Keep a disabled lane focused on an exact source that can restore a
visible molecular transition.

### Checkpoint 5260 source priorities

Prioritize source reviews where an exact cited supplement has become
available or an existing comparison can resolve a concrete publication
claim. Check its document identity, then identify which workflow instance
it supports. When a figure and its Methods name different equipment or
reagents, show both and identify the route modeled. Where a named original
is still unread, keep its stage open.

### Checkpoint 5280 source priorities

Prioritize nascent-RNA and end-capture workflows with distinct sample
pooling, analytical QC, or read-processing stages. Verify each physical
handoff against the defining study. Preserve alternative reagent or run
assignments as conditional until a source selects one. Continue the
disabled lane on preparations with a recoverable original or one
specific verifier failure.

### Checkpoint 5300 source priorities

Prioritize small-RNA library methods whose cited guides specify terminal
chemistry or primer footprints that the graph currently leaves open.
Check the ordered molecule and the actual reaction input independently.
Use a conditional contact when the source selects a kit family but
leaves the study member open. Keep a separate disabled lane for exact
missing originals or a specific publication check that can be resolved.

### Checkpoint 5320 source priorities

Prioritize native RNA structure and modification assays where a physical
library transition is still summarized as a readout or manufacturer
handoff. Check the original for the retained strand, end chemistry and
separate analytical branches. Use computed local contacts to narrow
unresolved PCR geometry where the precursor and primers support them.

### Checkpoint 5340 source priorities

Prioritize source-stated adapter ends and primer orders that may have
been derived from a trimming motif or a related kit. Compare the whole
order, including blocked termini, with the exact source table. Keep the
reference conditional when a study reagent is unresolved. Use the
disabled lane to resolve explicit source-access or reaction-level
publication blockers.

### Checkpoint 5360 source priorities

Prioritize physical pool membership, retained material and acquisition
boundaries where the source provides separate library routes. For a
source-oligo mismatch, check the exact registered document and cache
identity before modifying the molecule. Focus the disabled lane with
specific original PDFs or unresolved reaction checks that can be tested
against the publication gate.

### Checkpoint 5380 source priorities

Prioritize source-dependent transitions still rendered as a generic or
unresolved step. Recover the exact cited procedure where possible and
replace each supported portion with the explicit operation, its inputs,
and its outputs. Keep analytical withdrawals and molecular pools
separate. Record the precise dependency that remains open when a
published figure or accessible extract covers only part of the route.

### Checkpoint 5400 source priorities

Prioritize chromatin contact and proximity libraries where a cited
method can establish a known molecular end, an independent precursor,
or the scope of a sequencing entry. Confirm which portions of the
workflow the original delegates and which the study implements locally.
Keep repeat reviews tied to an exact newly accessible original or a
specific unverified chemistry relation.

### Checkpoint 5420 source priorities

Prioritize exact historical kit manuals and study documents that
distinguish the physical sequencing run from subsequent read handling.
Trace material independently through each actual lane or assay.
Where a reported cycle count describes a minimum, a dark-cycle recipe,
or a computational trim, keep the exact acquisition mask open until
a source provides it.

### Checkpoint 5440 source priorities

Prioritize spatial library and barcode workflows with a source-backed
choice of precursor, indexing input or sequencing branch. Trace
multiple preparations independently until the study explicitly joins
or pools them. When a registered cited original is inaccessible, keep
its scope visible and check related figures or supplements for the
specific supported molecular relations.

### Checkpoint 5460 source priorities

Prioritize in-situ and native affinity readouts with separate analytical
cycles, recovered products, or modality-specific preparations. Verify
which oligos are introduced at each stage, which remain carried from a
previous stage, and whether the source describes physical removal or a
computational exclusion. Check citations for concrete gaps before
revisiting public read evidence.

### Checkpoint 5480 source priorities

All 839 current catalogue entries have an audit ledger visit. The source
register has 22 reviewed records and one accepted missing-information
record, with 471 in progress and 344 blocked. COMRADES is the remaining
identity-only entry without a source record. A visit and a closed source
review measure different outcomes.

Prioritize open reviews with an identified, accessible original and a
specific question that determines the next model edit or clears a
publication gate. For each such case, record which operation the
original supports and whether it applies to the preparation shown.
When the exact source remains inaccessible, carry forward its locator
and access result so later passes can target that dependency.

### Checkpoint 5500 source priorities

Prioritize source gaps whose resolution could enable an actual repair.
A processed-site table or analysis notebook can clarify computational
read handling. For unresolved library geometry, target papers, original
supplementary oligo tables, and historical kit instructions that assign
physical stocks and contacts. Check visible sequence and graph eligibility
independently when a disabled entry has a private preview.

### Checkpoint 5520 source priorities

Prioritize stage-specific library repairs where the named kit or cited
predecessor can establish the incoming substrate and one or both primer
contacts. When a guide documents a different branch or remains a version
comparator, record that fact with its exact revision. Preserve unresolved
study-specific sequence assignments. Use the reviewed originals to check
which analytical aliquots leave the production route before loading.

### Checkpoint 5540 source priorities

Prioritize unresolved sequencing-library steps with a cited revision,
kit part number, or clearly identified original table. Verify the study
uses that stock in the selected branch before bringing its published
sequence into the diagram. Where a guide identifies a stock family but
leaves the study member open, preserve the known scaffold and carry the
unassigned bases as a placeholder. Check that the schematic retains the
identity of the material entering cleanup, QC and loading.

### Checkpoint 5560 source priorities

Prioritize disabled entries with a concrete publication blocker and a new
source path that can resolve it. Start from the exact failing source item
or molecular assertion. If a guide establishes a shared binding motif,
keep that relationship visible while leaving complete primer orders and
native substrate geometry open wherever they remain unassigned. For
documented entries, verify that sequence-derived or fluorescence-derived
measurements are attached to the correct library and physical aliquot.

### Checkpoint 5580 source priorities

Prioritize disabled entries with a named data supplement or directly
delegated preparation that is reachable through a verified original
route. Review the relevant section before broadening a search. Record
publisher and institutional retrieval results against the same source
identity. Apply a supported repair only where the source establishes the
molecular starting material, reagent scope, or terminal handoff.

### Checkpoint 5600 source priorities

Prioritize source-only entries with an accessible defining paper and
chemistry supplement, and disabled graphs where exact source-supported
states can replace a specific unresolved operation. Record graph coverage
separately from source review. For a disabled entry with a partial model,
verify the publication blocker directly and name the next original
needed to address it. Preserve the distinction between instrument setup,
library preparation and post-acquisition processing.

### Checkpoint 5620 source priorities

Prioritize source-only entries whose new original supports a concrete
library route and disabled models whose next repair has a named
supplement or guide. A publisher proof with the printed DOI can establish
the acquisition and individual operations it specifies. Check separately
for omitted attachments and resolve the exact kit scope before making
base-level claims. Record the version and recovery route in the source
manifest.

### Checkpoint 5640 source priorities

Prioritize source-identified gaps in final sample allocation and library
geometry. For disabled workflows, attempt a specific repair from a
recovered original. Record private previews separately from publishable
pages, including failures of the visible-sequence gate or missing
source coverage. Keep the study run settings separate from valid
vendor-reference geometry when the exact stock is still unassigned.

### Checkpoint 5660 source priorities

Prioritize remaining cases where an available source changes a specific
unresolved reaction, stock, or output. For disabled entries, check the
publication gate against the current graph before selecting the source.
Record which failing assertion the new evidence addresses. Keep
repeated access failures in the existing source record until a distinct
retrieval route or an original document becomes available.

### Checkpoint 5680 source priorities

Prioritize audit findings that expose a state or run declaration the
current verifier can check directly. Test that the declared comparison
matches the specific PCR precursor, aliquot boundary, or acquired role
shown in the protocol. Preserve evidence limits where an exact historical
attachment or stock still needs verification. Treat computational read
reordering and index extraction as read handling after acquisition.

### Checkpoint 5700 source priorities

A source-declared cycle count can be present in a sequencing plan whose
acquired-role list is empty because it also lacks exact primer geometry.
The next acquisition audit should start with BOLORAMIS, CHEM-map,
Spatial VDJ, and TF-ChRDP, where the model currently supplies read
lengths without an explicit acquired-role list. Compare each endpoint
with the selected sample in the original Methods. Keep the known
instrument acquisition visible wherever it is supported and retain
unresolved primer locations. Once these paths are reviewed, assess
whether a shared verifier can flag this mismatch without misclassifying
conditional read settings or unknown acquisition.

The chemistry audit now flags a plan that gives read lengths without
declared roles or primer-derived roles and leaves explicitly unspecified
acquisition alone. This is an advisory warning. A cycle count by itself
does not identify the acquired read or its molecular footprint.
The shared renderer for multiple sequencing endpoints now uses declared
acquisition roles when rendering an unresolved endpoint. With no role
declaration it shows a generic sequencing output and the source limitation.
Audit single-endpoint pages separately where their legacy read tables
can take precedence over a graph declaration.

For the remaining checkpoint entries, use available originals to target
a specific publication blocker or an explicit fallback in a disabled
graph. Record the evidence that changes the reaction model and the
remaining publication blockers separately. A verified local repair can
leave publication blocked.

### Checkpoint 5720 source priorities

A static scan found 57 partial sequencing-plan declarations with
explicit acquisition roles in documented directories that use the
shared batch renderer. Check the actual single-endpoint render paths
first. Compare the graph roles and cycles with the page read table.
Start with Tell-seq, ChIPmentation and CUTAC, then check whether the
same paths handle platform-specific acquisition roles. Trace any
conflict to the selected source run before changing the displayed
readout. Keep custom read specifications where they contain verified
features or read uses that primer geometry cannot provide.

The shared fallback now renders graph-declared roles, cycle counts
and read uses for a single endpoint without exact primer geometry.
It preserves platform-specific read names and the motor-driven nanopore
description. With no declared acquisition it leaves handling undetermined.
Custom protocol tables retain their verified sample-dependent fields.

### Checkpoint 5740 source priorities

Audit documented pages with multiple partial sequencing plans. Some
report a common page-level read table, as PARS does for its two SOLiD
libraries. Check whether each table applies to every represented endpoint.
Where source-reported acquisition or analysis differs between endpoints,
preserve the separate roles and uses. Keep source-supported common tables
where the plans share the same run declaration. Review exact and partial
plans together so that an endpoint never inherits a neighbouring run's
readout.

The renderer now gives differing partial acquisition declarations
separate endpoint tables when the page has no curated table. It retains
the curated view for endpoints that intentionally share a table. The
RiboMethSeq preview verifies separate paired MiSeq and single HiSeq
sections using the source's instrument assignments.

### Checkpoint 5760 source priorities

Start with the exact-geometry endpoints in Spatial ATAC–RNA-seq and
Spatial CUT&Tag–RNA-seq. Their models have confirmed biological read
roles and compatible primer geometry while the study-specific index
acquisition is unresolved. The exact table currently labels omitted
roles as not acquired. Review the sources and distinguish a source-known
absence from an unassigned role before changing the shared behavior.
Keep confirmed reads visible and audit other callers that rely on the
current explicit exclusion of roles.

Exact sequencing plans can now mark individual acquisition roles as
unassigned alongside confirmed reads. These roles keep any compatible
primer illustration and are excluded from acquired-cycle derivation.
Use original run metadata for the selected endpoint. An index sequence,
its barcode width and a manufacturer's recommended mask each describe
different evidence from the study's executed acquisition.

### Checkpoint 5780 source priorities

Review fixed cycle-count declarations whose sources provide a minimum,
physical barcode width or processed read length. Start from the cases
flagged in the acquisition audit. Keep the study's observed run
settings separate from reference sizing and read processing, and check
which display or analysis depends on the fixed value before changing
it. Retain the source wording when a single observed count is unresolved.

The graph can now qualify cycle counts from a source minimum or
recommendation, and graph-based read tables display that qualification.
Raw counts remain unassigned when the only number describes trimming,
alignment, or the physical barcode.

### Checkpoint 5800 source priorities

Return to disabled protocols with multiple unresolved PCR or ligation
steps and available original documents. Start with the endogenous
profiling routes in SPOTS, SPATIAL Hi-C/RNA, Excision-seq, and SMART-seq-total.
For each entry, identify the specific precursor or end model that the
source can improve before editing. Check linked procedural references
for that operation and preserve individual blockers for publication.

### Checkpoint 5820 source priorities

The presentation audit identifies published protocols whose visible
reaction paths still offer little sequence coverage despite passing the
publication gate. Verify the current previews and start with native
analytical routes in QuRIE-seq, ARM-seq, TCP-seq, and POINT. Compare the
highest-priority missing molecular state with the original source and
its procedural references. Bring a source-qualified intermediate into
its reaction when the model supports it. Keep conditional comparison
panels separate from the actual step and record any unresolved source
or model dependency.

### Checkpoint 5840 source priorities

A static scan found 15 documented pages that render a separate
walkthrough and a full graph section. The 5820 NJU-seq and SNU-Seq
repairs needed changes in both paths before the new states were visible
on the page. Start with mNET-seq, iCLIP, HydraPsiSeq, and HydEn-seq.
Compare their visible steps with the corresponding graph inputs and
outputs. Reuse graph states in the visible view where the paths match.
Retain an explicit comparison when the walkthrough depicts a different
source-qualified branch. Check that grouping preserves branch order,
material continuity, and visible sequence.

### Checkpoint 5860 source priorities

Review end-repair and tailing steps where a source establishes the end
class but leaves the internal bases or fragment length unresolved.
Start with the selected endogenous Micro-C and sci-Hi-C preparations
and compare their representations with the dated NEBNext USER adapter
reference. Check the actual precursor and following ligation. Preserve
known polarity and pairing while keeping unknown positions out of
read-cycle arithmetic. Keep plain end repair separate from any
additional phosphorylation or tailing that the source assigns.

The shared end-preparation functions can retain paired, length-open
inserts and distinguish each unassigned 5′ group from a known
hydroxyl or phosphate. The Nagano and Stevens paths now show the
blunt AluI substrate and the opposing 3′ dA overhangs at separate steps.

### Checkpoint 5880 source priorities

Follow the prepared ends into the adapter ligation step. Prefer cases
that declare both physical reagent ends but leave the ligated product
unresolved. Check that the diagram uses the actual retained substrate,
that the displayed contacts agree with the declared bases and polarity,
and that formation of a covalent junction is supported separately.
Retain an explicit source limit when only one reagent end is known.

The chemistry audit now flags incompatible marked cohesive ends. It
compares the drawn strand polarity and complementary bases. It leaves
contacts unresolved when sequence evidence is incomplete and does not
use base pairing as evidence of covalent sealing.

### Checkpoint 5900 source priorities

Review the ligation-ready panels where the two end classes are known
but the displayed substrate comes from a separate reference. Start with
native analytical routes whose current graph already carries the
prepared stock across cleanup or allocation. Match the panel to that
stock and distinguish compatible annealing from a source-supported
sealed junction. Use any cohesive-end warning to inspect the specific
marked span, then resolve the source or representation issue that
caused it.

### Checkpoint 5920 source priorities

Review cross-protocol prepared inputs and directly reused constructors.
Start with the native analytical routes in Spatial VDJ, MAESTER, R2C2,
and CapSeq. Check the original source for the material stage and source
version that the consumer actually uses. Compare the exported graph
state with the first consumer reaction and keep source-qualified
limits on any inherited components. When changing a reused helper,
find and test its other callers as well. The CITE-seq compatibility
failure after checkpoint 5860 showed that a passing owner build alone
could miss a broken consumer call.

### Checkpoint 5940 source priorities

Triage prepared-input inventory candidates by the first operation that
uses the material. Distinguish external intermediate products from
ordinary kit reagents and locally prepared stocks. For an external
intermediate, check the cited original and the consumed stage before
declaring a handoff. Use an explicit source-named boundary when the
stage is documented and the producer revision or molecular state is
still unresolved. Verify the input in the consuming graph.

### Checkpoint 5960 source priorities

Return to disabled analytical protocols with existing private graphs
and a small, specific publication blocker. Treat previous preview
results as triage only. Recheck each selected original and delegated
method, then rebuild the selected graph locally to identify the active
gate. Restore catalogue status only after the repaired schematic passes
the current verifier, visible-sequence check, and pairing lint. Keep
the exact open source or modelling question in the review for each
entry that remains disabled.

### Checkpoint 5980 source priorities

Prioritize disabled entries with accessible, unread procedural
originals. The current open-source inventory lists 165 disabled entries
with open checklist rows, including 12 for which every open original
is marked available. Check each local original's identity before counting
it as available for review. Start with the applicable chemistry methods
or supplements and recover only the step that each source supports.
Rebuild the affected graph and apply the same publication checks as
checkpoint 5960.

### Checkpoint 6000 source priorities

Prioritize source access by the named blocker in each disabled graph.
Many available supplement rows are result tables, figure files, or
members of the same archive. Check the original's contents and role
before assigning a chemistry review. Use the exact source identity
rather than the number of open rows to rank candidates. Resume a
specific molecular or acquisition repair when the reviewed material
provides the missing evidence, and record the precise access failure
for a relevant procedural original that remains inaccessible.

The publication audit currently accepts a placeholder segment rendered
with the arbitrary text `AAAA` as fixed sequence. Reproduced through
`Scene`, `workflow_panel()`, and `has_sequence_step()`. Carry the model's
placeholder flag through SVG rendering and have the verifier break the
sequence run at those spans. Add the rendered regression and check the
public catalogue before promoting any affected private diagrams.

The verifier now skips placeholder chunks in ordinary strand rows and
placeholder glyphs on routed strands. The stricter check exposed an
AIRR UMI 5′ RACE diagram that relied on base-looking placeholders.
Its first reaction now renders the documented poly(A) RNA substrate.
The proprietary primer and barcode regions retain their source limits.

### Checkpoint 6020 source priorities

Return to disabled analytical graphs whose missing information can
be located in an exact, accessible original. Check the corrected
visible-sequence gate as part of each repair. A typed placeholder
may preserve a known molecular length, polarity or pairing geometry
while its bases remain unresolved.

### Checkpoint 6040 source priorities

Prioritize blocked library branches where the defining method specifies
a kit or inherited preparation and the immediate substrate is already
identified. Read the named original and compare its version, material
stage, local exceptions, and the step it supplies. Record confirmed
primer or adapter intervals where they land in the reaction. A
compatible kit reference can clarify what the missing evidence is
without assigning a study reagent or restoring publication.

### Checkpoint 6060 source priorities

Review library endpoints where multiple runs or branches are shown.
Use the study's sample and run metadata to determine whether branches
consume one prepared stock, independently constructed libraries, or
an unassigned comparison. Draw the preparation once when the source
states that it was reused, with separate physical allocations and
acquisition roles. Review the cited library methods before sampling
any public reads. Keep unresolved exact primers and adapter identities
on the affected preparation branch.

### Checkpoint 6080 source priorities

Inspect acquisition boundaries where a preparation is also split for
quality control, comparison, or size selection. Record which material
actually enters the sequencing pool and the fate of the other branches.
Separate physical sample or stock splits from software filters.
Preserve known molecular states on the retained path and use source run
metadata only for the matching preparation.

### Checkpoint 6100 source priorities

Review library decisions driven by a measurement, including cycle
selection, input-volume adjustment and library acceptance. Show the
analytical aliquot separately from the retained production stock, and
connect the result to the production decision when the paper makes
that dependency explicit. Preserve the unknown assay reagent identities
and the actual downstream cycle or volume assignment when the source
does not specify them.

### Checkpoint 6120 source priorities

Check whether the workflow diagram exposes the analytical reaction
that supplies a production condition. Follow derived conditions such
as cycle counts back to their measurement on the graph while keeping
the analytical DNA outside the production lineage. Show that
measurement and its input allocation without redrawing the shared
preparation. Prioritize workflows with a verified decision edge and
a hidden analytical reaction.

The shared graph renderer now follows a produced condition to its
precursor view. A synthetic graph verifies that a measurement and its
calculation appear once, with the shared split drawn once and the
production template path intact. Rebuilt inDrop v2 and scRepli-seq
previews show their previously hidden diagnostic interpretations.

### Checkpoint 6140 source priorities

Prioritize analytical assays that are described on a public schematic
but still have an unmodeled source-supported production decision.
Trace explicit conditions for pooling, normalization or acceptance.
When source evidence only establishes an independent QC measurement,
keep the aliquot and result on that analytical branch without adding
a production dependency.

### Checkpoint 6160 source priorities

Prioritize disabled entries with a concrete missing production step
and a verified procedural source that can resolve it. Start with
the actual retained state, trace the cited library operation and
its visible sequence, then recheck the complete route and its
publication gates. Record which required model or source obligation
remains when the available evidence supports a partial repair.

### Checkpoint 6180 source priorities

Prioritize open publication items that name a specific original
supplement, workbook, or product insert. Verify the cited revision
and the operation it supplies before using it. Update molecular
claims or acquisition fields when the original supports the change.
Treat deposited read lengths, conditional example contacts and
exact run cycles as separate evidence. Retain the publication
block wherever a required part still lacks support.

### Checkpoint 6200 source priorities

Prioritize maintainer-only entries where the defining article or a
checked supplement supplies a sequence but the entry lacks a
renderable reaction. Check that the sequence identifies the actual
reaction participant and that the source establishes its operation.
Use the normal publication verifier on the complete graph and
record the remaining gate separately from preview availability.

### Checkpoint 6220 source priorities

Prioritize disabled entries that now pass the visible-reaction check
and have one remaining, specific publication blocker. Inspect the
required source item directly and confirm whether it describes a
missing original, an unmodeled molecular transition, or a run
assignment the available evidence cannot establish. Count a graph
factory with defaulted arguments in the audit and state which
variant the audit evaluates.

### Checkpoint 6240 source priorities

Prioritize public schematics whose typed acquisition fields disagree
with their cited Methods or run documentation. Verify the study
instrument and distinguish acquired roles and cycle counts from
deposited read lengths and computational trimming. Review disabled
entries when the same correction determines a publication gate.

### Checkpoint 6260 source priorities

Prioritize public sequencing plans that inherit acquired roles from
the set of reference primer footprints. Check the original methods
for actual mate and index acquisition. Keep a supported footprint
available as reference geometry when the run role remains unassigned.
Check that the schematic distinguishes instrument acquisition from
demultiplexing, trimming and downstream read use.

### Checkpoint 6280 source priorities

Continue through the remaining primer-backed plans with implicit
acquisition. Prioritize manufacturer guides and workflows that
offer several run modes. Record a documented recommendation as
such, retain compatible primer footprints, and leave the executed
run unassigned when the selected source gives no run record.

### Checkpoint 6300 source priorities

Prioritize public pages where a custom renderer may bypass typed
sequencing metadata. Compare the rendered acquisition labels with
the graph and with source evidence. Preserve reference primer
contacts where executed acquisition is unassigned and keep
manufacturer recommendations visibly qualified.

### Checkpoint 6320 source priorities

Continue through custom sequencing readouts. Reuse the graph-driven
primer binding view when the page presents the selected graph
terminal. Keep additional source-documented experiments separate
with their own roles and cycle evidence. Verify the table cells
in the rendered page, including identifier extraction,
demultiplexing and unassigned acquisition.

### Checkpoint 6340 source priorities

Prioritize public pages with several sequencing endpoints or
commercial and study-specific variants. Compare each caption and
table with the selected graph terminal and the cited source.
Correct contradictory index widths, role names and run plans.
Keep the independently sourced variants visible with their own
scope and verify all affected rendered readouts.

### Checkpoint 6360 source priorities

Prioritize pages where read names change during demultiplexing,
barcode extraction, overlapping mates or FASTQ reformatting.
Trace each published analysis input to its original acquisition role.
Use author-linked analysis code to resolve ambiguous naming when
its applicability is established, and retain read evidence limits
for other branches.

### Checkpoint 6380 source priorities

Prioritize protocols whose analysis reads have a different strand
orientation, end, or length from the acquired molecules. Trace the
read through clipping, reverse-complementing and mate merging to
the reported mapped interval. Fix consequential read labels and
keep the acquired lengths, processed windows and physical library
coordinates distinct.

### Checkpoint 6400 source priorities

Return to molecular-state fallbacks. Prioritize a verified end repair,
tailing or ligation operation whose diagram hides known duplex or
overhang geometry behind an opaque state. Preserve the unknown insert
and reagent details. Follow the actual retained state into the next
reaction and verify pairing and the corresponding graph gate.

### Checkpoint 6420 source priorities

Prioritize source-supported ligation and cleanup chains where the
prepared substrate has known end geometry but the next reaction
loses that state. Carry the retained material through workup and
into the actual ligation input. Show source-qualified contacts and
separate modeled products from remaining unknown junctions.

### Checkpoint 6440 source priorities

Prioritize ligation inputs where a verified local end contact is
already displayed but the product becomes an opaque state. Preserve
the source-established strand topology in the selected ligation
product while leaving unresolved adapter arms and sealed junction
coordinates open. Verify the retained product and its next reaction.

### Checkpoint 6460 source priorities

Prioritize source-supported ligated or copied strand states that
become opaque before the next primer contact. Trace the selected
physical molecule through cleanup and use verifiable local contacts
where the evidence establishes binding. Leave the opposite site or
whole product unresolved when only one contact can be checked.

### Checkpoint 6480 source priorities

Prioritize sequential primer contacts and released transcription products
where the drawn register hides the verified sequence relationship. Check
original MARS-seq against its own source after the MARS-seq2.0 correction.
For staged primer contacts, keep the incoming template and newly made
strands distinct and attach each checked contact to the corresponding
material. Preserve unresolved sites and full-product boundaries.

### Checkpoint 6500 source priorities

Prioritize custom renderers that declare source-qualified molecular
views without showing them in the generated page. Inspect the built
page as well as the graph. Use the existing annotation slots where
possible and keep conditional reference panels separate from physical
reaction inputs. Confirm each recovered view appears once, with its
evidence limits visible. Reuse the page assembly check on compatible
renderers that should reject missing slots.
For changed public pages, run the focused sequence-index export after
model edits are complete to check the second graph consumer.

### Checkpoint 6520 source priorities

Prioritize rendered-view coverage in the remaining custom pages. Compare
declared titles, captions and targets with a freshly built page before
changing it. Investigate apparent omissions individually, including
wording differences and deliberately private views. When independent
molecular scenes share a caption, render each in its own figure so a
product cannot look paired to a preceding view's substrate. Keep source
evidence limits visible beside the contact or junction they qualify.
After checking these candidates, return to the disabled repair inventory.
Prioritize a missing physical handoff or publication gate with a specific
defining source or delegated methods locator already identified. Verify
the reserved source revision and apply only the supported route.
For kit families, check whether a documented later guide can support
a conditional operation order or geometry. Preserve any already
established molecular region across the modeled handoff and keep the
historical stock identity open when the original leaves it unspecified.
When changing a protocol helper, check its note expressions as well as
its page and graph consumers. Build the affected notes with an empty
source cache before pushing changes to helpers used by Markdown.

### Checkpoint 6540 source priorities

Prioritize routes where the defining method and delegated original
establish an indexed library or a separately acquired component, but the
graph drops the material before its final handoff. Check the actual
terminal stock, its lineage and the run plan. Show separate analytical
aliquots and independently sequenced components at their own graph
endpoints. When a current kit guide supplies a conditional comparison,
keep the historical study stock and any unknown read geometry open.

### Checkpoint 6560 source priorities

Prioritize source-supported decision points between cleanup and
sequencing. Follow the measured aliquot to its analytical endpoint and
tie any documented selection or pooling decision to the retained
preparation. Keep the assay result separate from the physical material.
Where a source offers alternative assays or leaves allocation open,
show the supported class without selecting an instrument or assigning
an aliquot size. Use the same retained material in its page and in the
sequence-index export.

### Checkpoint 6580 source priorities

Prioritize a publication blocker with a concrete next source or a
known molecular transition already supported by the defining originals.
Use the retained physical stock to check any reported acquisition and
distinguish it from downstream read filtering. Where a primer or
adapter body remains open, preserve source-supported end topology
and mark only the unresolved interval. Review delegated procedures
before considering public reads, and keep disabled protocols out of
the published count until the complete route passes.

### Checkpoint 6600 source priorities

Prioritize a disabled route where the defining original and its
delegated preparation support the next missing molecular state.
Check that a later primer, ligation or sequencing view uses the
actual retained precursor. Where only a local contact is supported,
derive it from that precursor and preserve unknown distal geometry.
Recheck the publication gate after repairing the route and record
the specific remaining source or model dependency if it stays disabled.

### Checkpoint 6620 source priorities

Prioritize disabled entries with a concrete delegated methods or
vendor original that can be inspected. Verify the cited revision,
then compare its stated template, reagent contributions and local
exceptions with the defining article. Use only supported details to
repair the next missing reaction. At the end of the source pass,
record the exact remaining publication blocker and test the affected
graph, page, note and sequence export.

### Checkpoint 6640 source priorities

Prioritize protocols where the source establishes the order of
adapter attachment, blocking, deblocking or copying, but the
schematic drops the intermediate that the next reaction consumes.
Keep known ends, strand polarity and identifiers in that retained
state. Inspect any delegated original that controls the handoff and
record its applicability to the specific preparation. Recheck the
publication gate against the supported route and record the precise
remaining dependency for disabled entries.

### Checkpoint 6660 source priorities

Prioritize disabled entries where a published table, supplement or
cited original can resolve the next required state. Review the
binding or ligation register against the physical precursor, then
recheck the complete route and the gate that blocked publication.
Use a conditional comparison only where the actual stock or contact
remains unassigned. Record the concrete evidence required to revisit
that boundary instead of promoting a representative diagram.

### Checkpoint 6680 source priorities

Prioritize source-dependent entries where a distinct original can
settle a reagent, substrate or library identity. Filter the open
source inventory by preparation scope, then verify the cached
document identity against the manifest and cited revision. Check the
positive details against the rendered reaction before updating the
model. Record any unread delegate or open molecular contact and keep
the route disabled until its full evidence and presentation pass.
Start with disabled graphs that have the fewest open publication
requirements, then verify their generated reaction panels separately.
An uncovered source item may represent several original documents
or missing reactions. Review that scope before judging whether it
can be closed in the current pass.

### Checkpoint 6700 source priorities

Prioritize a remaining disabled molecular route when its paper names
an accessible definitive table, a particular vendor revision or an
original procedural handoff whose applicability can be checked.
Use the remaining requirements and visible reaction sequence check to
identify what would make the route publishable. If a checked original
supports only a local contact, carry that state through the physical
handoff and record separately what still prevents promotion.

### Checkpoint 6720 source priorities

Prioritize a remaining disabled route where the author specifies a
stock, kit revision or library method that can settle the next
ligation or copying state. Compare the original with the modeled
substrate and trace it through cleanup into the actual next reaction.
Preserve separate analytical material and computational read
selection. Recheck the visible reaction sequence and all remaining
publication requirements after each supported repair.

### Checkpoint 6740 source priorities

Prioritize distinct legacy routes with an exact stock or primer
reference already in the source cache. Verify its role and scope
against the defining Methods and supplement before deriving the
retained intermediate. Check the rendered primer or end view in the
reaction it actually informs, and keep conditional reference products
distinct from occupied study molecules. Reassess the publication
blocker on the completed page as well as in the graph.

### Checkpoint 6760 source priorities

Prioritize source-supported sequencing inputs that still appear as
generic mixtures or reconstructed endpoints. Check the original
workup and the retained substrate before moving a sequence view
into its consuming reaction. For legacy commercial kits, compare the
study's named stock and procedural exceptions with the dated guide.
Record the concrete unresolved reaction or source rather than assigning
a complete product from a reference sequence alone.

### Checkpoint 6780 source priorities

Trace pooled inputs back to their allocations. When an original gives a
fixed number of aliquots from a modeled stock, check whether each consumed
product is connected to that stock through its own treatment. For pools
of independently collected samples or variable numbers of wells, keep
the representative route and identify the provenance and limits of the
other inputs. Start with Microwell-seq and Hybrid Bag-seq, whose graphs
declare separate tube products near a pooling operation. Check the
original workup before deciding whether either is a disconnected branch.

### Checkpoint 6800 source priorities

Check whether the pool verifier counts two references to one material as
two contributions. A valid pool may have distinct aliquots from one
stock or distinct preparations with the same sequence. In either case
the graph needs separate material identities. Add a focused regression
for this distinction and run the existing graph builders to find
affected protocols. Fix any repeated stock references from the original
workup before continuing to the next unresolved handoffs.

### Checkpoint 6820 source priorities

Prioritize disabled schematics that already display an evidence-backed
sequence and report one remaining publication item. Read the underlying
item because one inventory label can cover several missing sources or
steps. Close an item only when its required original and every relevant
delegated method support the resulting graph and visible reaction steps.
Start with CAP-seq and MAZTER-seq. For branches that remain blocked,
document which original or molecule still prevents release and what the
sources inspected in this round establish.

### Checkpoint 6840 source priorities

Audit the handoff from instrument acquisition to deposited reads where
the archive and the source protocol describe different boundaries. Keep
instrument cycles, submitted read lengths and any trimming evidence
distinct. Check the existing sequencing declarations and their renders
before deciding how to represent archive layout in the model. Use
per-run records when a study used several layouts. A deposited read
length does not establish a primer contact or clear an open source item.
Continue prioritizing disabled protocols with relevant originals in
hand and tractable publication requirements.

### Checkpoint 6860 source priorities

The round ledgers contain at least one audit for all 839 current
catalogue entries. The catalogue still has 333 disabled entries.
For follow-up, rank disabled entries by unresolved evidence and the
availability of the exact source that can resolve it. Start with
early Illumina library methods where the defining Methods or a cited
original is retrievable and the next molecular assignment is concrete.
Check the publication verifier after each proposed repair. Record the
specific evidence still required wherever the repair cannot clear it.

### Checkpoint 6880 source priorities

Prioritize source-supported geometry on partially specified DNA.
Revisit ChIA-Drop and ChIPmentation, then compare nearby unresolved
ligation and tagmentation cases. Check whether each incoming stock
keeps its known strand count, polarity, terminal bases and affinity
association through the next reaction. A representative oligo contact
can be checked on that stock only when the source identifies the
precursor. Keep unresolved bases symbolic and record the precise
missing source or linkage.

### Checkpoint 6900 source priorities

Inspect extension reactions that declare multiple template inputs.
The runtime inventory found candidates in which the materials may
instead be co-present populations or may have different roles during
copying. Start with the native library routes in GENIE-ATAC and RIC-seq.
Use the cited original to identify the copied template, priming
substrate and output in each view. Require joining geometry where two
contributors form one continuous product and preserve distinct materials
where the reaction processes independent molecules.

### Checkpoint 6920 source priorities

Prioritize PCR declarations whose geometry refers to the same state
object as the reaction's output and lacks that object among its inputs.
This runtime signal identifies possible precursor attribution problems.
Check the original and the incoming molecule before changing a graph.
Start with native STRT-C1 and mcSCRB-seq cDNA preamplification. Where a
documented first copy supplies the missing contact, trace it before
amplification. Keep the final reference product separate from the
actual precursor when the first copy remains unresolved.

### Checkpoint 6940 source priorities

Continue the PCR precursor audit with remaining native analytical
routes. Check Pixel-seq and SMART-seq-total first. The runtime flag is a lead
for reviewing an individual reaction. A matching state may describe
a genuinely unchanged copied region. Confirm how that region reaches
the incoming template and whether the geometry is an actual contact
or a reference product. Evaluate surfacing positive output-as-input
matches in the verifier before considering a publication gate.

### Checkpoint 6960 source priorities

Follow PCR inputs back through cleanup, aliquoting and the initial
copy reactions. Use the new diagnostic to prioritize definite references
to an output state. Review adjacent cases where only one arm or one
molecular lineage survives workup. Keep a contact conditional when the
published source establishes an oligo order but leaves its occurrence
in the recovered template unresolved.

### Checkpoint 6980 source priorities

Prioritize source-bound publication holds where the exact missing
original is now available or a documented source discrepancy can be
resolved. Revisit the remaining local geometry only after confirming the
source governs that sample and route. Record individual source and
molecular questions when one hold covers several gaps. Check that the
model and rendered reaction agree before changing catalogue status.

### Checkpoint 7000 source priorities

Prioritize source-limited native libraries where published Methods
identify the cleanup eluate or the next physical destination, but the
schematic still drops that parent state. Compare the defining source
with any delegated protocol and assign only their shared or explicitly
inherited operations. Where a source gives acquisition cycles and
archive metadata reports a different boundary, carry both observations
with their respective scope.

### Checkpoint 7020 source priorities

Prioritize source-resolved discrepancies in library cleanup and
sequence acquisition. Inspect the claimed source location and version
before treating a difference as a publication discrepancy. When the
paper gives a specific workup that differs from a cited vendor
procedure, follow the study workup and preserve the recovered
molecule into its documented next step. Keep unassigned base regions
symbolic and record which evidence would resolve each open claim.

### Checkpoint 7040 source priorities

Review protocols that assert one PCR primer contact while leaving the
other end unresolved. Start with the actual retained template. Trace it
through cleanup or sampling, check that the displayed footprint stays
on the same strand, and record the cited method or stock that would
establish the opposite site. Where a reference view supplies the only
footprint, keep that view conditional. Compare the reaction panel with
the graph so another displayed population cannot be mistaken for the
template. Preserve publication holds when the native route is open.

### Checkpoint 7060 source priorities

Follow up on the CEL-Seq and MARS-seq transcription panels across
analytical library preparations. Trace the transcribed sequence to the
recovered DNA, check the coding and template strand labels, and align
the released RNA to the copied interval in the rendered diagram.
Distinguish retained DNA, newly copied control RNA, and original RNA
or cleavage remnants where the source establishes those populations.
Record uncertain carryover through cleanup without assigning physical
recovery from a diagram alone.

### Checkpoint 7080 source priorities

Follow newly synthesized cDNA from reverse transcription into the first
DNA copying or PCR step. Prefer cases where a reference primer extension
already identifies a contact but the modeled precursor still drops the
recovered cDNA, its paired RNA, or a terminal feature. Inspect the cited
source for the operation that exposes or retains each population.
Keep verified contact, possible off-products and unresolved recovery
visible at their respective steps.

### Checkpoint 7100 source priorities

Review native DNA end processing before adapter ligation. Trace the
recovered DNA through repair, A-tailing, or phosphorylation into the
next reaction. Show source-established strand geometry and terminal
bases with a symbolic interior where needed. Keep vendor reference
geometry conditional when the study kit revision or selected variant
is unresolved. Verify that the ligation consumes the depicted end.

### Checkpoint 7120 source priorities

Review branches that combine physical aliquots, distinct molecular
populations, or alternative published routes. Verify which stored or
recovered aliquot enters each reaction and which alternatives apply to
the selected sample. Where the source describes a quality-control
withdrawal, keep the production material on its own path through
cleanup, pooling, or loading. Record recovery limits without assigning
relative quantities that the source does not establish.

### Checkpoint 7140 source priorities

Use the open-originals report to prioritize unresolved molecular
steps with relevant originals already available in the source cache.
Start with disabled protocols where an original could resolve the
publication hold. Check source identity and scope before reusing a
download. Record the inspected section and how it changes the
specific held claim. Check duplicates and supplementary data for
relevance to that claim. Preserve holds that still need source access
or independent confirmation.

### Checkpoint 7160 source priorities

Follow unread vendor manuals and predecessor methods that define an
open native library step. Match the cited kit, revision, or paper to
the cached original before using its details. Identify which part of
the actual library it supplies and retain study-specific exceptions.
When the matching original remains inaccessible, record the missing
locator and keep any evidence from a different revision conditional.

### Checkpoint 7180 source priorities

Prioritize unresolved vendor dependencies that already have a
specific kit or catalogue identifier in the study. Use versioned
manuals and verified archived locators to identify the relevant
library step. Document an exact retrieval failure where it occurs
and apply a conditional comparator only when its shared component
or chemistry can be established.

### Checkpoint 7200 source priorities

Return to disabled protocols with explicit PCR-geometry fallbacks.
Prioritize cases where a cited original supplies a primer or contact
and the graph already identifies the actual precursor. Verify the
precursor, orientation and extent of the contact together before
replacing a fallback. Keep a contact conditional when it depends on an
unassigned physical population and record any independent publication
hold that remains.

### Checkpoint 7220 source priorities

Review PCR fallbacks where a single-stranded or asymmetric
intermediate enters amplification. Check which primer can bind the
incoming strand and whether the first copy creates a verified site
for the other primer. Treat sequential primer extension and duplex
amplification as separate model claims. Preserve uncertainty when
the first copy crosses an unassigned boundary, modified base or
non-nucleotide spacer.

### Checkpoint 7240 source priorities

Review native analytical routes that use a circular template before
amplification or that release a linear product from a closed library.
Trace the selected molecule through joining, cleanup and first copying.
Check whether the source establishes strand topology, junction
occupancy and the copied interval. Keep linear carryover and other
possible molecules distinct through the actual physical workup.

### Checkpoint 7260 source priorities

Follow native tagmentation products from the transferred adapters
through enzyme release, gap filling and the first primer extension.
Verify which stock supplies each reaction and when the source
establishes a filled duplex. Keep the transferred and copied strands
distinct and leave unknown adapter-arm sequence or occupancy open.

### Checkpoint 7280 source priorities

Rank disabled protocols by the current graph publication diagnostics
and the relevance of available originals. Start with a graph that
reports zero or one blocker, then check its source record and rendered
reaction against the full site requirements. A graph may omit the
specific dependency that caused the hold. Resolve it from evidence
or record it explicitly before reconsidering catalogue status.

### Checkpoint 7300 source priorities

Continue the publication-hold review on native analytical libraries
with a specific unresolved source or rendering check. Trace the
hold back to the selected study input and identify the original that
can resolve it. Where another workflow supplies a preparation, verify
the actual versioned material and chemistry. Keep conditional
reference sequences outside the native reaction unless their
applicability is established.

### Checkpoint 7320 source priorities

Rank the remaining near-publication holds by whether a specific
unreviewed original can settle the modeled reaction, product handoff
or sequencing assignment. Use the recent ledgers to avoid repeating
the same bounded inspection. Revisit a recorded hold when a newly
available original or a test of material continuity can change the
result. Treat mature graph structure and verified publication evidence
as separate checks when selecting private previews for review.

### Checkpoint 7340 source priorities

Check whether a graph diagnostic names an unreviewed original,
an uncovered graph node with an already reviewed original, or an
unresolved molecular relation. PAT-seq showed why this distinction
matters when choosing a next action. Use the reviewed source where
it supports the exact step and stock. Keep the remaining molecular
and visible-sequence checks on the publication path.

### Checkpoint 7360 source priorities

Return to rendered protocols with repeated unavailable PCR or
ligation geometry and generic unresolved operations. Rank by the
calls reached on the actual published route. Give preference to a
specific fallback that an identified original or a verified local
contact can resolve. Retain the disabled repair queue for subsequent
batches with new source evidence.

### Checkpoint 7380 source priorities

Continue the review of published workflows where a generic step
stands in for a known reaction. Identify the substrate and structural
reagents before replacing the fallback. Model the reported reaction
type and keep unknown contacts or products explicit. Use a conditional
reference view for a contact established only on a representative
library or in a different kit revision.

### Checkpoint 7400 source priorities

Check whether a broad library-preparation step combines chemical
transformation with physical recovery. Place known reactions, washes,
and fractions on the material path so the next step receives the
recovered substrate. If the source names multiple platform variants,
check whether they share a physical stock before assigning a split.

### Checkpoint 7420 source priorities

Rank fallback instances by traversing the inputs of each sequencing
endpoint. This counts repeated reactions in the graph and keeps
disconnected reference examples out of the initial ranking. Check
the selected experimental route and exact source scope before
assigning work. Retain the stock and reaction distinctions established
in checkpoints 7380 and 7400.

### Checkpoint 7440 source priorities

Trace reagent custody through reactions that run in the same tube
and through allocations from a shared stock. Use the source to
distinguish a fresh reagent addition from a contribution already
present in the mixture. Keep the primer species and contacts open
when the cited source names only a commercial stock.

### Checkpoint 7460 source priorities

Trace each primer through the product present when it is first used.
Check whether the template is recovered single-stranded material, a
first copying product, or an already amplified duplex. Assign contacts
only where the selected source establishes the input and oligo. Keep
partial or reference-only contacts explicit in the drawing.

### Checkpoint 7480 source priorities

Follow confirmed local primer contacts through the molecular copies
they produce. Check that the copied strand, subsequent primer input,
and sequencing features correspond to that same precursor. When a
kit or earlier method supplies the sequence, record the exact revision
and the scope of any inferred continuity.

### Checkpoint 7500 source priorities

Review branches that compare preparation variants or route a
production library through an analytical aliquot. Establish which
inputs share a physical stock before declaring a split or pool.
Check the source-defined material entering each endpoint, including
aliquots, retained stock, and reactions that may share a kit name.

### Checkpoint 7520 source priorities

Trace production-library inputs back through recovery, especially
where a published guide supplies an illustrative duplex or terminal
sequence. Keep the illustration available for checking local contacts.
Use the recovered study material for the reaction input and preserve
the source boundary for any unassigned junction or library population.

### Checkpoint 7540 source priorities

Review unresolved ligation geometries where one local end may be
recoverable from the defining source or an applicable kit guide.
Check donor and acceptor stocks independently. Show the supported end
or contact at the reaction and retain uncertainty for the full stock
and sealed product where the evidence leaves them open.

### Checkpoint 7560 source priorities

Follow reported end chemistry through the next transformation and
physical recovery. Where the source fixes strand orientation, a
phosphate, or an overhang, carry that feature into the actual
ligation-ready state. Keep unknown insert bases symbolic and retain
separate states for closed junctions and unreacted ends.

### Checkpoint 7580 source priorities

Check copied intervals and strand names in native analytical RNA
workflows. Verify where the copy starts and stops and distinguish
molecular ambiguity from an unknown sequence. Keep released products,
the retained template and possible carryover separately identifiable.
Use the cited original to distinguish an actual joined or paired
precursor from a reference drawing.

### Checkpoint 7600 source priorities

Prioritize disabled protocols with relevant originals marked available
or unread in the source-review inventory. Confirm the local original and
its applicability to the specific publication hold. Inspect defining and
delegated sources before public-read analysis. Recheck the visible
reaction sequence, endpoint, and site inclusion before changing status.
Record when the available document addresses a different route or leaves
the publication hold open.

### Checkpoint 7620 source priorities

Of 333 disabled entries, 234 have a private graph and a module-declared
preview renderer that ran in an empty-source build. Of those, 171 show
a concrete sequence in a visible reaction. Sixty-nine have visible
sequence and one reported graph publication issue. The other 99
include nine with a separate build wrapper, 82 with protocol tools
but no renderer, and eight without protocol tools. A single issue can
cover several missing sources or reaction assignments.

Use the remaining graph issues and the source checklist to choose
repairs. Prioritize a specific open requirement with a credible
original over a broad source hold, and finish the affected molecular
handoff before testing publication eligibility. Keep graph-only entries
in the repair inventory.

### Checkpoint 7640 source priorities

Review graph-only disabled protocols where originals establish a
sequence-bearing material through the terminal reaction. Check for an
actual library endpoint and source-scoped readout before adding a
private preview. If the endpoint is unproven, record the missing
handoff and verify any narrower repair on the graph. Use the same
publication gates before a status change.

### Checkpoint 7660 source priorities

A graph-only survey of the 82 disabled entries with tools and no
builder found 36 with visible sequence in a sequencing workflow, 42
without it, one without an NGS terminal, and three survey errors.
The survey exercised the generic workflow renderer in an empty-source
configuration. It did not establish publication eligibility.

For visible-sequence graphs, check the last supported material,
sequencing endpoint, and the precise source inventory gaps before
adding a private preview. For graph-only entries lacking sequence,
look for evidence that can supply an actual reaction interval before
adding a renderer.

### Checkpoint 7680 source priorities

Recheck potentially resolvable PCR geometry on published native
analytical routes. A static scan found 486 unavailable-geometry calls
in 316 documented protocol trees. Graph inspection found 758
instances in 313 of those protocols, including 32 steps in 28
protocols with sequence-bearing constructs among both template and
structural inputs. Structural inputs still need to be identified as
actual primers, and known sequence alone establishes no binding site.

Start with these steps. Confirm the primer role and the strand and
interval in the actual incoming material. Replace the fallback with
local or full geometry only where the corresponding source and
molecular checks pass. Record the dependency that remains open and
check whether it can be resolved from the cited original.

### Checkpoint 7700 source priorities

Prioritize unavailable adapter geometry where the actual adapter
input already has a sequence-bearing view, or where the actual
reaction has a source-qualified substrate end and an identified
adapter original. The graph survey recorded 106 unavailable
ligation steps in 58 documented protocols. Ten of those steps had
an already drawn adapter input. Two protocols returned survey errors
during concurrent edits and need to be rerun before ranking them.

Verify that the shown strand is the physical donor and that its
joining end is the end used in the selected reaction. Where the
original fixes only a local end, preserve that end and the uncertainty
about the full stock and sealed product. Conditional examples stay
separate from the incoming material.

### Checkpoint 7720 source priorities

Audit the graph and rendered readout for exact primer plans with
confirmed reads and other roles whose acquisition remains open.
The graph scan found four published protocols with declared index
primers outside both the acquired and unassigned role lists. Confirm
the active preparation and cited run description before assigning a
role. Also review cases where a minimum or recommended read length
may currently be presented as an observed instrument setting.

Keep a physical index window, a deposited read length, a vendor
recommendation and an observed run assignment distinct. Update
custom readout tables with the same plan fields, and check that the
rendered output preserves the scope of each source statement.

### Checkpoint 7740 source priorities

Check that custom sequencing sections preserve the graph's acquisition
status and cycle-count basis. A call-site scan found 15 published
protocols that use these fields somewhere in their tools and omit at
least one at an explicit readout call. Inspect the active plan and
render in each case because an omitted field can be empty or belong
to a different route.

Preserve each route's source-supported cycle qualifier and unassigned
roles where they apply. Verify that acquired reads without known
primer sites still appear with their published lengths and handling
when those details are established.

### Checkpoint 7760 source priorities

A static scan found 108 references to generic unresolved transitions
across 70 published protocol tool directories. The graph scan found
102 active steps of that kind across 57 protocols. Prioritize steps
on native analytical routes where the original establishes the
operation and the material it receives or yields. The aim is to
recover the physical handoff and represent the supported operation,
with any end, contact or stock uncertainty still explicit.

### Checkpoint 7780 source priorities

Prioritize still-open procedural originals for published protocols.
The source-review inventory has 31 available or unread vendor,
predecessor, detailed protocol, and linked-material records across 21
documented protocols. Some already have a bounded inspection note.
Verify the actual document, version, and applicable section before
changing the record or the model.

Follow the directly cited material for the selected route. Use an
original to settle component identity or a handoff where it can.
Keep a comparator's scope explicit. Record retrieval failures, and
leave public read analysis pending where a cited library method
remains uninspected.

### Checkpoint 7800 source priorities

Prioritize source records that are marked unavailable despite an
exact local path, and available supplements whose chemistry scope
remains unclassified. The inventory found 15 exact local paths marked
unavailable. The file's presence alone does not establish access to
the cited content. Check whether a suitable viewer exposes the
original figure, workbook cells, or full Methods. Record the original
identity, inspected panels or sheets, and applicability to the modeled
library. Leave derivatives outside the checkout.

### Checkpoint 7820 source priorities

Continue the original-format review for the remaining m6A-seq figure
and the next three TrAEL-seq workbooks. Use compatible viewers for
other cached supplements where rendering or document identity still
blocks review. For published protocols, prioritize directly cited
procedural originals that may establish a molecular handoff or
qualify the evidence shown on the schematic. Record the inspected
sections and keep study-specific details open where the original
does not establish them.

### Checkpoint 7840 source priorities

Prioritize active fallback steps whose cited originals could establish
the incoming molecule, its physical handoff, or an applicable read
assignment. For vendor-dependent steps, verify product and revision
against the defining study before carrying any geometry into its graph.
Keep period guides as contextual evidence when the exact kit or release
remains unassigned.

Finish the original-format review for the final TrAEL-seq workbook.
Keep inaccessible documents identifiable by their actual delivery
route and record the precise procedural section still needed.

### Checkpoint 7860 source priorities

Prioritize disabled native analytical graphs with assembled libraries
and an identified publication blocker. Compare the graph's actual
blockers with the original-source checklist. A checklist with no
currently open rows is only a starting point for that comparison.

Where delegated library and sequencing methods have been reviewed,
verify the exact public sequencing deposit, including sample, layout
and any trimming. If a surviving read interval can address a defined
adapter or junction question, sample a bounded number of reads and
record which positions the evidence covers. Inspectable processed
pairs that have already lost the relevant interval cannot establish
the physical end.

### Checkpoint 7880 source priorities

Prioritize disabled previews that fail the visible-reaction sequence
gate. Check whether verified oligos are confined to notes, order
tables or hidden panels. Integrate source-supported molecular inputs
into the relevant visible reaction. Keep analytical QC branches
separate from the physical sequencing library. Record the remaining
reason when the known sequence belongs only to QC or the historical
library input is still unverified.
Apply the three-base publication gate to fresh renders. The six-base
presentation ranking is a triage signal and can flag pages that already pass.

### Checkpoint 7900 source priorities

Continue the disabled preview audit using the actual three-base gate
on fresh builds. Trace source-verified strands already present in the
graph to the reaction that receives or yields them, including produced
inputs that a linear view can omit. Distinguish such renderer gaps
from partially assigned physical ends and unknown oligo orders.
Retain existing publication holds when they extend beyond visibility.

### Checkpoint 7920 source priorities

Prioritize remaining disabled native analytical previews with
a confirmed false result from the actual publication sequence check.
The 7900 follow-up to the six-base screen found 69 failing preview
files and 12 passing files in that 81-entry candidate snapshot.
Rebuild chosen previews before assigning the current outcome.

Inspect the sequence-bearing producer and consuming reaction
together. Add a visible graph path where it recovers a real input
branch. Where the source supplies only a control or comparator,
retain the native library limitation.

### Checkpoint 7940 source priorities

Prioritize disabled native analytical previews with one reported
graph publication problem and a passing visible-sequence check.
The current 333-entry disabled scan found 67 such candidates and
no preview with both checks clear. A single graph requirement can
cover several independent source and assembly gaps. Inspect its
actual scope and resolve the parts supported by the defining route,
with a current source record for anything still blocking publication.

### Checkpoint 7960 source priorities

Prioritize inaccessible supplements with a specific unresolved library
step. The Boyle supplement was recoverable from the publisher's article
asset even though the manuscript attachment remained inaccessible.
Check whether the publisher or official archive provides an exact
original for other blocked steps. Confirm the paper identity and
attachment scope before updating the graph or source record. A
different revision or a results-only supplement leaves any remaining
procedural requirement open.

### Checkpoint 7980 source priorities

Review already cached procedural originals that earlier capped rounds
left unread before retrying previously blocked download routes. Revisit
the 5PSeq publication check against the recovered Table S2 and account
for the individual reagents and operations that its methods establish.
Record the PCR and readout details that still need evidence. Add other
disabled candidates whose remaining blockers identify a particular
original or a molecular relation that can be checked locally.

### Checkpoint 8000 acquisition and reagent priorities

Prioritize disabled previews where the native graph now accounts for the
source inventory but acquisition or reagent identity is still provisional.
For 5PSeq, the original GEO family record ties by_mono_1_p (GSM1541704)
to SRX756027. Check the exact experiment and run metadata for the declared
layout and length. Keep archive layout, processed read length and physical
sequencer cycle counts separate. Complete the procedural source checklist
before sampling any reads. For other protocols, prioritize a named stock,
run or missing end relation that can change the displayed chemistry.

### Checkpoint 8020 production PCR priorities

Return to published schematics that contain an unavailable PCR geometry
declaration. Select production reactions that already display an identified
primer and a retained incoming template. Inspect whether a source-backed
contact is representable on that exact material, or whether the earlier
state dropped an established sequence or geometry. Apply single-contact
geometry only where the specified strand qualifies. Leave conditional
contacts on reference views and keep whole-reaction uncertainty visible.
Keep candidates with concrete blocked original sources in the queue.

### Checkpoint 8040 asymmetric PCR contacts

Inspect native PCR reactions whose incoming material is a single strand
or an asymmetric founder scene. Structure-seq2, DMS-MaPseq and TGIRT-seq
show that a verified copying contact can coexist with unresolved full
PCR geometry. Test whether the shared representation can validate each
contact against a named strand in the actual graph material while
preserving both strands and the remaining uncertainty. Review generic
validator invariants alongside the native cases, including whether the
unavailable state rejects manually declared primer contacts.

### Checkpoint 8060 source-qualified PCR input contacts

Apply the named-strand PCR geometry where a production reaction already
supplies the physical precursor and oligo input established by the source.
Prioritize protocols with verified local contacts represented as detached
views. DMS-MaPseq and human NET-seq have concrete local evidence to check
first. Keep vendor examples and conditional precursor reconstructions in
their reference views. Continue the production PCR queue with new
protocols that meet the same evidence standard.

### Checkpoint 8080 circular and multi-template PCR inputs

Prioritize source-qualified contacts that are still detached because the
actual precursor is a closed circle or the reaction carries several
template classes. Check whether each modeled contact belongs to a
specific physical input and whether it crosses the circular closure or
a spacer. Preserve the closed state and shared primer stock. Compare
human NET-seq, Rend-seq and DM-tRNA-seq as candidate cases. Continue the
production PCR queue with newly reviewed protocols and retain explicit
holds for unresolved native stocks or sites.

### Checkpoint 8100 production PCR contact follow-up

Use the closed and mixed-input checks where the actual selected native
template and primer stock already support a local binding claim. Review
PARIS native human readout and Ribose-seq as candidates. Keep contacts
from historical kit examples conditional unless the exact study input
qualifies. Continue the production PCR queue with newly reviewed
protocols, including verified contacts on retained post-cleanup states.

### Checkpoint 8120 single-primer production PCR

Check published protocols in which one reported primer species amplifies
both ends but the incoming strand or asymmetric founders support only a
local contact. Begin with the original Quartz-seq M primer. Keep the
single physical primer input, check its footprint on the retained strand,
and leave the other contact and full product unresolved where needed.
Tighten the graph invariant and cover it with a regression check if the
named-strand geometry lacks this representation. Continue the production
PCR queue alongside these cases.

### Checkpoint 8140 physical oligo chemistry

Review production primer contacts where the paper specifies modified
DNA and the sequence model currently rejects it. Start with snmC2T-seq
ISPCR23_2. Preserve each printed deoxyuridine and its 5′ block. Check
whether the local DNA site can be represented with explicit residue
identity and retain open polymerase or product behavior. Unknown sugar
and RNA primers still require their own source-qualified geometry.
Continue other retained-template audits in parallel.

### Checkpoint 8160 disabled previews with newly checkable contacts

Return to disabled previews where the current molecular input and known
primer can now use a checked local contact. Prioritize 5PSeq, CAP-seq and
the Boyle 2008 Solexa DNase library where prior reviews identified actual
orders or retained intermediates. Reopen the precise condition that
prevents a source-backed contact and fix it where the cached originals
qualify. Keep conditional examples distinct from actual templates.
Evaluate public eligibility only after checking the whole library and
sequencing route, and continue the source-blocked inventory in parallel.

### Checkpoint 8180 publication requirements after PCR contact checks

Reassess disabled protocols whose remaining graph hold names a specific
unread original, stock revision or missing relation. The recent disabled
batch verified local PCR contacts while leaving native library and
sequencing requirements open. Prioritize recoverable original materials
that could establish a complete route or narrow a concrete publication
hold. Use the existing sequence, graph and site checks together before
changing status. Check named kit editions and delegated originals before
considering deposited reads.

### Checkpoint 8200 publisher supplements linked to native library steps

Prioritize source holds with an exact journal article identifier and a
named procedural table or attachment. Rend-seq Table S4 was recovered
from the publisher archive even though the corresponding manuscript
download remained inaccessible. Check publisher attachment identity
and contents before applying any orders. Separate native library rows
from validation, comparison and later-revision rows. Retain the
existing publication gates while continuing checks on native PCR and
sequencing geometry.

### Checkpoint 8220 ligation precursor and local end evidence

Return to active unavailable adapter-ligation geometries. Check the
runtime reaction and the exact substrate or adapter end that the source
already establishes. Preserve a documented blunt, cohesive, splinted
or single-stranded end on the retained input independently of whether
the sealed product can be assigned. Use the actual graph reagent and
substrate when the source qualifies both. Keep precursor evidence and
native bond occupancy explicit. Continue precise source holds for the
remaining stocks and prioritize newly reviewed catalogue entries.

### Checkpoint 8240 retained donor evidence

Use the runtime graph inventory to select active adapter-ligation
fallbacks with a drawn donor sequence or declared terminal mark.
Review the original for stock identity and end chemistry before
promoting a contact into the ligation-ready view. Keep evidence for
the donor, the contact and the sealed junction distinct. Continue
logging source blockers and keep current publication gates in force.

### Checkpoint 8260 positive evidence for disabled previews

Start with disabled graphs that still fail the visible-sequence gate
and have a specific unreviewed procedural source or a source-known oligo
already declared outside the affected reaction. Follow the original and
trace each supported oligo through the physical input or output. Keep
closed reference details out of the publication check. Recheck the
remaining publication gates before changing any catalogue status.

### Checkpoint 8280 disabled graph build coverage

Inventory disabled entries with protocol tools and no built local
preview. Attempt a private build when the module exposes a page
builder. Record actual graph-only entries and source-dependent build
failures. Prioritize a verified missing component or source locator
ahead of repeating sequence-gate checks on unchanged previews.

### Checkpoint 8300 sequence-bearing handoffs in private previews

Continue through disabled graph-only entries with existing molecular
states. Before adding a preview, trace the selected substrate or
product through allocation and recovery to the relevant graph branch.
Use exact source orders where they are established and identify the
specific original required for the rest. The previous checkpoint
restored 19 previews, six with a sequence-bearing reaction. Use both
the graph and visible-sequence checks when assessing publication.

### Checkpoint 8320 workbook orders and native reaction boundaries

Continue Spatial Hi-C-RNA from the recovered issue-version Table S7.
Match each named order to the Hi-C or RNA branch in STAR Methods,
then check what the ordered sequence establishes about the reaction.
Trace the source's barcodes, linkers and PCR stocks without choosing an
unassigned sample or channel. In parallel, prioritize other disabled
routes with a named supplemental workbook and a verified publisher
article identifier. Record access and compare attachment contents
before using a candidate asset.

### Checkpoint 8340 primer contacts on retained library inputs

Use the verified scGR-seq reporter repair as a comparison when auditing
active PCR fallbacks with a source-known primer. Check which strand
carries the site before amplification and which contacts arise on an
extension product. For Spatial Hi-C-RNA, separate the named handle
primers from the indexed members in Table S7 and match each to the
specific retained preparation in STAR Methods. Record unidentified
sample assignments and actual library endpoints before considering
public reads or changing catalogue status.

### Checkpoint 8360 retained one-contact PCR cases

Prioritize active PCR fallbacks with a named primer and an exact
end-bearing input already constructed in the graph. Use a typed
single-strand contact only when the sequence belongs to the actual
retained preparation. Keep the reciprocal site on an explicit first
daughter where the source supports that copy. If the historical order
or precursor remains open, retain the fallback and record the precise
original or physical step that would resolve it.

### Checkpoint 8380 carried PCR preparations and analytical aliquots

Continue active PCR fallback review where the graph already has a
source-qualified template or primer stock. Check the physical split
around analytical dilutions, intermediate cleanups and amplifications.
Carry the known molecular state only along the preparation that retains
it. Verify primer contacts independently on the incoming material and
any first copy. Use pairing checks to catch presentation that obscures
independent molecular populations.

### Checkpoint 8400 sequencing input after library QC

Follow the production stock beyond analytical PCR, concentration
measurement and size checks. Verify that a graph consumes the
matching retained library at pooling and loading, and that analytical
readouts affect only the decisions reported by the source. Where the
stock keeps a sequence-qualified duplex or an established internal
junction, preserve it across the documented physical handoffs. Give
priority to disabled routes whose remaining gaps can be resolved
from the originals already in the archive.

### Checkpoint 8420 readout provenance at the loaded stock

Audit sequencing plans with a named instrument and a retained library
but unresolved read assignments. Compare the defining acquisition
methods and applicable originals with the exact selected preparation.
Separate reported instrument cycles, sample-index roles and deposited
read lengths. Assign physical primer contacts only when the loaded
library geometry supports them. Prioritize a specific resolvable
publication hold where the existing source record identifies one.

### Checkpoint 8440 match individual archive records to selected preparations

Continue unresolved readout reviews where the paper links a specimen
or experiment that matches the actual graph branch. Check primary
methods and archived application-read descriptors, then retain
sample-specific platform differences on the corresponding page.
Record fixed deposited spans only where the descriptor supplies the
boundary. Leave instrument cycles and index roles open when the
records do not establish them. Continue source-qualified repairs to
the loaded library in parallel.

### Checkpoint 8460 read roles grounded in the selected molecule

Continue from verified archive matches to source-supported read roles.
Check whether an inline tag, UMI or sample index is physically carried
by the selected library and whether the source assigns it to a read.
Derive a span only from a supported layout and known molecule geometry.
Keep file-level read roles separate from instrument cycles and
computational trimming. Prioritize a specific open requirement where a
cached original or verified archive descriptor can support the repair.

### Checkpoint 8480 library features before settling read positions

Use the readout reviews to find a physical feature or junction that
the defining source establishes but the selected library still omits.
Trace it into the relevant reaction and through the retained product.
Keep conditional comparisons and visible reaction states explicit.
For disabled entries, check whether the recovered evidence resolves
the existing publication hold and verify the full route before any
catalogue change.

### Checkpoint 8500 remaining evidence for publication candidates

Start with 5PSeq, whose private preview passed the graph and visible
sequence checks at checkpoint 8480. Verify the defining and delegated
library originals and determine what remains open for its selected
sample index and library ends. In parallel, identify disabled entries
with comparably specific blockers and a recoverable original. A
preview passing both checks is a candidate for review. Change its
catalogue status only after verifying the selected source-backed route
and the publication requirements.

### Checkpoint 8520 single remaining publication holds

Prioritize disabled previews that already show sequence in a visible
reaction and report one remaining graph hold. Inspect the specific
unaccounted source item against its original and the selected route.
Where the source establishes where a material goes, attach that evidence
to the existing reaction or add the physical step if it is missing.
Where the original leaves the item unresolved, record the precise hold
and keep the entry disabled. Rerun the full publication gate before
changing any catalogue status.

### Checkpoint 8540 original documents that can change the next action

Rotate targets after the two passes on nearly publishable previews.
Start with source-only records and disabled schematics for which an
exact publisher supplement, historically cited manual, or procedural
original can be checked. Use the existing open source checklist to
identify what the document could establish. Review the defining
route first. If retrieval fails, record the actual route and disposition
and move to a candidate where evidence can support a graph change.

### Checkpoint 8560 visible sequence and repeated PCR fallbacks

Use the 8540 preview results to revisit AP-seq, ChIP-BS-seq and
ChIP-exo. Check whether a source-supported oligo or retained region
can enter an actual visible reaction. A reference isolated from the
selected route does not close that gate. Continue in parallel on a
fresh set of native protocols with repeated PCR fallbacks. Start with
one concrete substrate contact and propagate only what the sources
establish through later operations.

### Checkpoint 8580 known end geometry on partially specified duplexes

Select library preparations that report blunt repair, dA tailing or
adapter ligation but lose the retained duplex or an internal feature
in the drawing. Follow the actual source-selected molecule through
recovery. Draw known end polarity and paired unknown intervals even
where the bases are unavailable. Keep study-specific oligo occupancy
open unless the original supports it, and verify that the known
geometry survives the handoff into the next reaction.

### Checkpoint 8600 keep recovered end states at the next reaction

Continue the duplex pass on a fresh set. Prioritize a verified physical
end or oligo segment that disappears at cleanup, recovery, or loading,
especially where the next step rebuilds its input independently.
Reuse the retained molecular state at that handoff and distinguish
selection from new bond formation. Recheck the disabled d-seq and
G4access visible-reaction failures only against applicable originals.

### Checkpoint 8620 distinguish carried reagents from fresh additions

Use the original ATAC-seq PCR repair as a pattern where a source
reports continued cycling in an existing preparation, an analytical
withdrawal, or sequential copies in one tube. Follow the remaining
production template and reagent contributions through the graph.
Represent a distinct fresh supply where the original specifies one.
When a PCR emits an amplicon and carried oligos, identify its product
explicitly so the chemistry checker can validate the intended output.

### Checkpoint 8640 separate molecules in a pooled preparation

Extend the staged-reaction pass to protocols that pool wells, beads or
independently indexed libraries before cleanup or further amplification.
Check whether the graph keeps the selected molecule, its barcode and
the separately supplied peer populations through the handoff. Keep
the same retained molecule where the operation only groups
or allocates material. Show a new joined strand only where the source
specifies a molecular joining reaction.

### Checkpoint 8660 physical joins and the tracked input strands

Return to DNA microscopy and Prox-seq, and add native analytical
protocols with a source-established joining reaction. Check that the
graph identifies each physical contributor, separates annealing from
bond formation, and carries the resulting molecule through recovery.
Use the retained graph states in compact diagrams. Keep exact sites
conditional when the source establishes the join class but leaves
substrate occupancy open.

Checkpoint 8620 CI exposed a notes-rendering regression in the TERA-seq
RTA panel. Scene validation marks the free arm correctly, but plain
text fact expansion lost the nonpairing annotation. The docs builder
now retains that annotation in fenced computed scenes. The rebuilt
notes and diagrams passed the repository-wide pairing lint.

### Checkpoint 8680 splints, connectors and copied templates

Extend the joining audit to cases where an oligo can position
reactants without becoming part of the final molecule. Track the
actual named helper strand through the appropriate reaction view.
Keep the sealed junction and primer-derived regions on the recovered
molecule. Revisit documented antibody-readout examples and a fresh
set of cases with an actionable local contact.

### Checkpoint 8700 exact procedural originals for commercial end steps

Use the SCITO-seq source-check recovery to target library steps that
depend on an exact manual, supplement or delegated original. Prefer
cases where reviewing that document could establish a selected oligo
order, reagent assignment or local contact. Keep edition identity and
study applicability explicit. Record the actual access failure or
remaining assignment where the candidate original leaves it open.

### Checkpoint 8720 match library evidence to selected archive records

Follow a source-established molecule into a matched archived sample
where a primer, terminal interval or acquisition setting remains open.
Check the article and applicable delegated NGS methods before
considering read analysis. Inspect sample, run, layout and trimming
metadata first. Use a fixed read span only when the descriptor or
source establishes its boundary, and record a concrete blocker for
any proposed read check that cannot resolve the molecular question.

### Checkpoint 8740 recover local sequence evidence for incomplete reactions

Prioritize disabled entries with a concrete procedural source to check,
then revisit remaining ligation or PCR fallbacks where a source can
establish an ordered oligo, known end, or verified local contact. Keep
the native precursor or second contact open when the evidence only
supports one end. Carry archive checks forward only where the matched
sample can inform that specific reaction.

### Checkpoint 8760 resolve publication blockers tied to a specific source

Start from the current publication holds. Prefer cases where an identified
original can resolve a required reaction sequence or narrow a declared
limitation. Check the visible sequence gate alongside the graph’s source
and terminal requirements. Retain the publication hold where any of
those requirements remain open. Record the next specific evidence target.

### Checkpoint 8780 prioritize the shortest supported path to publication

Among disabled entries with visible sequence in a reaction, prioritize
graphs with few remaining publication errors and a concrete evidence
target. Validate the coverage behind each error before changing any
requirement. Keep a separate source-recovery lane for entries whose
defining supplement can unlock the visible sequence gate.

### Checkpoint 8800 start from available reaction evidence

When a broad publication hold remains, start with an accessible defining
table or exact kit reference that can resolve a concrete operation.
Prioritize cases where the graph can carry an observed oligo or retained
molecule into the actual next reaction. Use the resulting graph and page
to check whether the publication hold can be closed. Preserve any remaining
constraints at the step they affect.

### Checkpoint 8820 verify retained identity across reaction boundaries

Prioritize steps whose input view loses a verified adapter, barcode,
primer, or paired strand carried by the preceding material. Reuse that
material through recovery and allocation. For a molecular operation,
derive the changed interval from the incoming state and keep unknown
ends explicit. Recheck publication eligibility against the fresh preview.

### Checkpoint 8840 separate analytical reactions from production

Extend the QC branch repair to workflows where the original names an
analytical PCR, gel, or quantification on an allocated fraction. Follow
the retained production strand and reagents separately. Add only the
analytical operations established by that source, keeping unresolved
analytical primer contacts and products explicit. Check that the ordinary
production preview still tracks the selected molecule.

### Checkpoint 8860 put verified oligos on the reactions that use them

Review visible-sequence failures and unresolved ligation and PCR cases
where the defining table or an applicable vendor original gives an
ordered strand. Trace that order to a physical reaction input and any
verified local contact. Keep component inventories, conditional views
and production states faithful to their source scope. Recheck both
publication gates before changing status.

### Checkpoint 8880 verify ligation-ready ends and their first retained products

Start with cases where the originals identify the end modification or
adapter donor but the graph jumps to a role-only product. Represent both
physical contributors at the reported join, preserve unknown sequence
and occupancy, and follow the source-supported product interval into
recovery. Keep source-scoped reference joins distinct from native study
assignments.

### Checkpoint 8900 connect final molecular states to physical readout

Prioritize handoffs where a source-verified copied or ligated strand loses
its sequence or identifier before sequencing preparation. Trace the
selected molecule through physical cleanup, loading, and the reported
acquisition. Keep deposited spans and computational filtering separate
from instrument cycles and molecular changes. Preserve unknown loaded
primers or index roles at their respective steps.

### Checkpoint 8920 distinguish copied strands from their templates

Prioritize extension, reverse transcription and fill-in cases where the
source defines a local priming contact or copy boundary. Carry the original
template and the known primer-derived product interval as separate strands.
Follow the selected copy through the next cleanup or ligation, preserving
its identifier and end chemistry. Verify the normal page builder whenever
a graph endpoint or downstream handoff changes.

### Checkpoint 8940 replace complete PCR fallbacks where one contact is established

Start with unresolved PCRs whose retained precursor and an ordered
primer are available from the source. Use a single-contact geometry
only when that primer's occupied strand and local landing can be
established. Keep a conditional regional view where occupancy remains
unassigned. Check the first copy and later products separately where
the original supports their molecular relation.

### Checkpoint 8960 preserve topology when sequence is unresolved

Review visible reactions that still show role-only strands despite
source-supported duplex or single-strand geometry. Keep the paired
interval, strand polarity and known ends through the next physical
operation. Leave unassigned phosphates and unknown sequences explicit.
Where exact oligo evidence is available, place it on the supported
reaction input and recheck the publication gates.

### Checkpoint 8980 distinguish connectivity changes from strand layout

Review cases that use circularization, nick sealing or strand release
and currently rely on a role-only state for the result. Preserve the
tracked strand across the reaction. Represent a covalent junction only
where reported chemistry supports it, and track independent template,
donor, or helper strands separately. Check the first downstream copy
or cleanup against that state.

### Checkpoint 9000 track aliquots through selection

Start with PCR or ligation fallbacks downstream of a split or cleanup.
Follow the retained material into the next reaction and distinguish
discarded or measured aliquots from that material. Keep computational
selection on the readout path. Where a physical selection is documented,
carry forward the same selected strands and preserve the source's limits
on composition and geometry.

### Checkpoint 9020 follow accessible originals at remaining blockers

Every current catalogue entry has a recorded bounded pass. Prioritize
open source records where the exact defining or delegated original can
change a reaction model or a publication decision. Check whether listed
files are the relevant revision, duplicates, or analysis outputs. Record
the inspected section and its bearing on the unresolved step. Where
the original supports a repair, update the graph and rerun publication
checks before changing catalogue status.

### Checkpoint 9040 break down source-supported opaque transitions

Confirm that each flagged fallback runs in the selected graph. Where an
original describes a physical operation inside an opaque transition,
give that operation its own inputs and retained output. Preserve the
local uncertainty on any remaining unknown chemistry. Give the next
reaction the recovered molecule and verify the resulting sequence view.

### Checkpoint 9060 verify fallback use in the live graph

Run graph construction before ranking candidates. The scoped inventory
found 174 graphs with active MAGIC steps among 274 source-text matches.
Prioritize linked operations on the same material where the originals
establish order and retained products. Where chemistry remains opaque,
keep the boundary at the smallest source-supported interval and verify the
downstream handoff from the actual retained state.

### Checkpoint 9080 resolve blockers behind sequence-bearing disabled previews

Start with disabled previews that already show sequence in a reaction and
have no source block reported by the presentation inventory. Rebuild the
individual page and inspect its graph and original-source obligations.
Prioritize cases where an available original can resolve the blocking
handoff or sequencing endpoint. A visible sequence is one requirement.
Evaluate the remaining publication checks before restoring a listing.

### Checkpoint 9100 resolve missing sequences in visible reactions

Review disabled previews with no three consecutive known bases in a
visible strand. Check exact orders and study-specific reference sequences
against the original methods. Place a supported interval in the reaction
where its material participates, then rebuild and check the visible
sequence gate. Track separate blockers for publication and preserve
the disabled status until they are resolved.

### Checkpoint 9120 inspect protocols with few live publication blockers

Rank disabled sequence-bearing previews by the remaining issues returned
by the current graph. Read each issue and its underlying source
obligations. One graph item can cover several missing requirements.
Work first where a specific original can resolve the model or readout,
then rebuild and check the full publication conditions before changing
catalogue status.

### Checkpoint 9140 verify PCR geometry against retained precursors

The graph scan flagged 56 protocols in which a declared PCR footprint
uses a state object separate from the retained molecular input. Inspect
each selected reaction to distinguish a valid projection of a retained
strand from a footprint taken from an expected product or comparator.
Derive supported contacts from the actual precursor. Keep separate
reference views conditional where native occupancy remains unresolved.

### Checkpoint 9160 check ligation views against retained inputs

The graph scan flagged 189 protocols where a known ligation geometry
lacks an object-identical template scene. Check whether each selected
case is a valid local projection, a detached input, or an unsupported
contact. Reuse the retained stock where the source establishes its
geometry. Keep comparative views separate from the native junction,
and verify that each pictured seal follows the declared reaction inputs.

### Checkpoint 9180 trace both ligation inputs to the pictured junction

Start with the unreviewed candidates from the ligation scan, giving
priority to protocols with several flagged reactions. Read the source
for the actual substrate and adapter contributions. Distinguish an
annealed stock or local contact from the first covalent seal. Derive
the seal from the retained ends where possible and keep later joins
or contacts conditional when the evidence leaves them open.

### Checkpoint 9200 follow early ligation products into later reactions

Prioritize remaining ligation candidates with several joins and cases
where the first join determines which ends reach the next reaction.
Inspect the prepared stocks, the first supported seal, and the next
consumer of that product. Preserve known local geometry through cleanup
and stop the reconstruction where stock identity or attachment is open.

### Checkpoint 9220 preserve joined molecules through subsequent handling

For the remaining detached ligation views, follow the last source-supported
junction through cleanup, transfer and any second join. Draw newly sealed
bonds only on products of the step that seals them. When a later view
projects just one end, retain the earlier bond where it is visible and
label the projection locally. Keep unknown terminal geometry on the
particular stock or junction that remains unresolved.

### Checkpoint 9240 carry sealed products into the first downstream step

For each remaining candidate, inspect the first cleanup or other consumer
of the joined material as well as the ligation. Preserve the supported
junction in the retained fraction. If the readout depends on a region
outside that local view, keep the separate evidence limit on that region.

### Checkpoint 9260 verify continuity when a ligation begins with prepared material

Check whether the first ligation view depicts the actual retained
precursor. Follow that molecule through adapter attachment and the next
consumer. Preserve known ends and local joins if the full library cannot
be reconstructed. Keep unassigned adapter identity or occupancy on the
particular stock or bond for which the evidence is incomplete.

### Checkpoint 9280 preserve the newly joined end in downstream views

Review remaining candidates where cleanup or first-copy drawings may
replace the retained substrate. Carry the actual local junction where
supported. Keep protocol-specific evidence limits attached to the unknown
end, primer boundary or downstream physical association.

### Checkpoint 9300 resolve PCR contacts where the retained template permits

Return to source-known PCR operations with unresolved geometry. Check
the actual retained strand and ordered or study-qualified primer
contributions. Use a single-contact declaration only when a base-checked
site is on the retained duplex. Keep a comparator conditional and
record which native stock, site or product relation remains open.

### Checkpoint 9320 distinguish checked strand contacts from amplification

For another set of unresolved PCR operations, compare the last retained
state with the source’s primer stock and expected copy. Record a checked
local contact only on the indicated strand with support for extension.
When a source establishes pairing alone or identifies only a kit family,
retain the physical precursor and record what the evidence leaves open.

### Checkpoint 9340 verify primer lineage at the unresolved PCR boundary

Check how the selected strand and actual primer-bearing stock reach each
source PCR. A local footprint must belong to a retained strand or a
clearly labeled conditional copy. Clarify which events precede PCR and
which occur inside it, particularly when a stock is added only once.

### Checkpoint 9360 check which stock supplies the first PCR copy

Follow the selected molecule and the actual primer-bearing reagent into
each unresolved PCR. Where the source supports an initiating footprint,
check it on the retained strand and keep later contacts conditional
until the relevant copy is established. Where only the reagent name is
known, keep the exact order and binding position open.

### Checkpoint 9380 verify first-copy boundaries in sequential PCR

Trace the actual intermediate between local first-copy views and later
amplification. Check the primer footprint when the retained strand and
stock order permit it. Record the point at which actual product extent,
primer occupancy, or indexing remains unresolved.

### Checkpoint 9400 preserve the known primer site without inventing its partner

Trace each source-ordered primer against the retained substrate. Prefer
a verified local site when the other end or extent of copying remains
open. For historical kit references, keep precursor geometry and the
conditional comparison distinct and record the exact evidence gap.

### Checkpoint 9420 verify contacts on the selected molecular population

Confirm which retained strands and reagent contributions enter each
PCR. Check sequence footprints against that particular population.
Keep primer-binding evidence distinct from amplification and preserve
open companion populations where the source leaves their fate open.

### Checkpoint 9440 verify the recovered precursor across transfers and cleanup

Inspect PCR candidates where the input crosses a workup, transfer, or
first-copy boundary. Retain the actual stock, trace any supported local
contact, and record the evidence gap for an unassigned order or binding site.

### Checkpoint 9460 separate source-verified primer contacts from putative products

Match the reported primers to the actual recovered DNA strands. Check
partial contacts on the indicated strand, or label a reference window
conditional when the native strand or reagent is unassigned. Keep any
unresolved product or polymerase context on its own reaction.

### Checkpoint 9480 distinguish verified contacts across distinct library branches

Review the remaining PCR cases using the actual branch-specific template
and reagent stock. Compute local contacts only from a supported input.
Keep the sequence and precursor gaps explicit where the source establishes
a reaction but leaves the native stock or binding site open.

### Checkpoint 9500 follow primer and template contributions into amplification

Check whether the source distinguishes analytical and production aliquots,
and track the source-supported precursor interval through each modeled
product. Keep conditional daughter boundaries and native primer contacts
explicitly unresolved where the defining and delegated methods leave them open.

### Checkpoint 9520 distinguish the first copy from its reciprocal PCR template

Check whether a supported primer contact is on the retained first strand or
on a copy made during cycling. Use strand-contact geometry when the retained
input supports it. Keep mixed primer stocks and kit components tied to their
respective branch and retain the evidence limits on complete amplification.

### Checkpoint 9540 carry selected inserts across PCR and indexing

Use the recovered insert or aliquot to derive the next modeled product.
Check a primer contact against that same input when the source establishes
the arm. Record primer family, native orders and occupied sites at their
respective levels of evidence.

### Checkpoint 9560 attach primer contacts to the strand that enters PCR

When a selected strand survives cleanup and is the PCR input, attach any
checked contact to that strand. Derive contacts on later copies from the
first extension. Track separately allocated commercial stock and water
through the stage to which the report assigns them.

### Checkpoint 9580 distinguish retained intervals from later primer sites

Derive reference copies from the selected template and show each primer
on the molecule it contacts. Keep modeled insert intervals distinct when
flanking primer boundaries are unresolved.

### Checkpoint 9600 distinguish shared reagent stocks from allocated reactions

Follow the selected circular or linear template into PCR. Where a guide
describes a common reagent premix and separate sample and calibration wells,
trace the distinct aliquots from that premix while keeping the guide scope
explicit.

### Checkpoint 9620 follow same-well and branch-specific PCR inputs

Follow the selected eluate through initial extension and into cycling.
Show the primer and enzyme supplies that stay in the well. Where a source
uses different stock preparation on separate assay branches, retain that
difference in the graph.

### Checkpoint 9640 identify the prepared PCR mix and separately dispensed oligos

Check the stock labels and preparation order in the study and its cited kit
guide. Represent co-present components in the prepared mixture, and keep
separately added indexed primers and study-specific spike-ins traceable.

### Checkpoint 9660 trace informative intervals through PCR input workup

Carry source-backed barcode or insert intervals from the prior state into
the selected fragment class. Preserve the limits on native breakpoints and
occupied primer contacts. Record guide or study reagent allocations at the
stage where they enter.

### Checkpoint 9680 allocate PCR substrates and reagents per reaction

Where a source describes analytical and production PCR, or duplicate
amplifications after capture, give each reaction its own substrate and
reagent aliquots. Check graphics-based reagent tables when text extraction
only exposes captions.

### Checkpoint 9700 preserve source distinctions across PCR and library recovery

Check whether the source changes enzyme, template allocation or cleanup
between amplifications. Carry the recovered preparation into the next
reaction and qualify representative library drawings where the original
primer orders and native contacts remain open.

### Checkpoint 9720 trace PCR stocks through independently processed fractions

Give each separately amplified fraction its own reagent allocation. Derive
representative PCR products from the retained template and record unresolved
stock identity where the publication and manufacturer assign different names.

### Checkpoint 9740 distinguish reference primer contacts and named reaction stocks

Use the retained strand to calculate a conditional contact when the source
identifies a plausible primer family. Record separately added reagents and
co-present primer roles according to the recipe, with independent allocations
for matched branches.

### Checkpoint 9760 retain known material at unresolved adapter contacts

Continue checking the remaining PCR stock and template fallbacks. For ligation
fallbacks, carry the source-qualified substrate into the contact view and
through the workup, with explicit boundaries where donor ends and sealed
junctions remain open. Record current guide comparators with their own scope.

### Checkpoint 9780 trace the ligation-ready fraction and actual reagent additions

Follow the retained recipient and named adapter stock into each ligation.
Represent separate workups when the delegated method requires them, and select
an explicit source route when a control or reagent is optional. Preserve
source limits on strand contacts, sealed junctions and cleanup partitioning.

### Checkpoint 9800 preserve recipient views across adapter-ligation routes

Compare the selected graph and alternate routes at the same ligation. Show
the recovered recipient and structural stock in each view, including companion
strands where the source establishes their presence. Record kit-reference
reagents with their revision and keep unresolved native contacts open.

### Checkpoint 9820 trace supported operations after ligation

Inspect what the ligated preparation actually enters next. Distinguish
polymerase fill-in, digestion and physical recovery where the source
specifies them. When a named product's historical implementation is open,
keep period-guide steps explicitly inferred and preserve the available
recipient and adapter evidence.

### Checkpoint 9840 distinguish ligation fractions and supplied mixes

Where the same adapter is used on independently recovered material, trace each
branch to its actual ligation substrate. Distinguish neutralization and other
solution changes from separation. Identify buffer and enzyme contributions
according to the source stock and the way it is supplied.

### Checkpoint 9860 include direct fallback constructors

Inspect direct adapter-geometry constructor calls alongside the named fallback.
Remove obsolete helper declarations where the graph already carries the source
states. Replace generic contact placeholders with the actual retained substrate
and donor views where those are available, and mark known recipient polarity
independently of unresolved donor geometry.

### Checkpoint 9880 distinguish live ligation boundaries from unused helpers

Check whether a direct fallback is called by any graph route. Delete unused
branches and keep live fallbacks tied to the physical material they describe.
Where reagents are heated or recovered together before ligation, carry their
separate roles from that preparation into the contact view.

### Checkpoint 9900 audit generic ligation branches against actual callers

Check each helper's active operation types before treating a fallback as
part of the protocol. Retain the graph's explicit ligation stages and
record separately sourced additives as their own inputs. Check material
continuity and publication readiness after removing unused branches.
Use the constructed graph to count active fallback steps. A source scan also
finds unused branches and cannot establish the remaining graph workload.

### Checkpoint 9920 prioritize missing reactant views in constructed graphs

The default graphs at checkpoint 9900 expose 221 unresolved
`AdapterLigationGeometry` steps. An identity comparison flags 16 where
at least one declared reactant scene is absent by identity, and 21
where neither the template nor structural inputs have a scene to
compare. Use those results as leads. A view of one annealed stock can
cover the separately declared components of that stock. A conditional
contact can also use its own drawing when its scope is explicit.
Default-graph counts leave alternate routes for a separate check.

### Checkpoint 9940 follow supported intervals beyond ligation

Inspect missing reactant views from the graph scan and follow held ligation
products through cleanup and the next reaction or loading step. A drawn
duplex interior can remain traceable when the native ends, attached arms
and occupied contacts remain unresolved. Review alternate routes against
their own source evidence.

### Checkpoint 9960 distinguish ligation products from subsequent workups

Carry the retained ligation product into its next chemical or physical
operation. Where a documented workup cools, opens or recovers a preparation,
keep those states distinct and preserve the limits of the selected reference
on adapter arms and companion-strand fates.

### Checkpoint 9980 preserve junction intervals through preparative workup

Trace source-supported internal junctions through sonication or enzymatic
treatment and into the retained physical fraction. Keep the representative
interval visible while leaving whole ends, incomplete products and recovery
open. Distinguish catalyst inactivation and product digestion from physical
cleanup when the source separates those operations.

### Checkpoint 10000 trace recovered library stock into loading

Check the interval from final cleanup to acquisition for source-reported
elution, separate analytical portions, preparation of the loading mix and
any hold before loading. Preserve the molecular state of the retained stock
and confine instrument-reference steps to the documented revision and scope.

### Checkpoint 10020 prioritize repairable publication blockers

Use private graph diagnostics to prioritize disabled entries. Check the visible
reaction sequence requirement separately, including for legacy graphs that
report no graph blockers. Improve source-supported steps locally and retain
disabled status while a required source or publication check is open.

### Checkpoint 10040 distinguish visible sequences from a complete library route

For disabled graphs with few automated publication diagnostics, check
the actual rendered reaction and audit the evidence from the source
material through sequencing. A published replicate count or processed
read description can be recorded independently of unassigned stock,
primer, index or run identities. Keep unresolved originals listed with
their exact retrieval targets.

### Checkpoint 10060 verify acquisition against the selected material

Follow the retained library into source-reported acquisition. Preserve
instrument, run and read assignments only at the scope documented by the
authoritative source. When multiple run rounds or samples are reported,
keep programme-level facts distinct from any one pool's archived read
layout and leave physical primer and index geometry evidence-scoped.

### Checkpoint 10080 account for source-supported graph operations

Prioritize concrete verifier findings such as a missing source inventory
entry or an incomplete handoff to sequencing. Attach coverage only to
operations and inputs documented within the inspected scope. Keep kit,
oligo and molecular assembly questions open when the source establishes
the operation but leaves its implementation unresolved.

### Checkpoint 10100 use sample-scoped source evidence

Review verifier findings against the matched experiment. Use deposited
sample metadata for the named operations or acquisition it documents.
Keep exact oligos and the molecular handoff open where the original
methods or delegated preparation are still needed.

### Checkpoint 10120 connect verified workups to the sequenced material

Check that the stock reaching acquisition comes from the preparation
reported for that sample or fraction. Trace any separate analytical
aliquot and its reported measurement. Retain the source gate for open
molecular identities and uninspected methods revisions.

### Checkpoint 10140 preserve selected material through acquisition

Keep the selected library state attached to the reported sequencing
handoff, including when a control library is pooled for loading. Scope
instrument, cycle and index evidence to the samples and fractions
identified in the source.

### Checkpoint 10160 distinguish native construction from read processing

Trace the selected preparation to the reported instrument or facility.
Document the source-reported use of acquired reads separately from
the physical state. Keep conditional kit comparators and unresolved
flow-cell preparation visible as evidence limits.

### Checkpoint 10180 preserve source boundaries in acquisition and analysis

Use the reported post-amplification workup and the source's acquisition
evidence for the represented library. Record the computational read
selection independently of any physical sequence or lesion assignment.
A study-level deposit identifies a retrieval target while per-run
geometry still requires evidence for the matched sample.

### Checkpoint 10200 keep platform-specific supplies conditional

Check whether custom sequencing primers belong to a reported platform
or to the exact selected specimen. Display platform-specific orders
with their evidence scope and preserve uncertainty on the production
handoff. Record related author workflow steps with their own provenance.

### Checkpoint 10220 scope loading to the published instrument

Check how the selected library reaches the reported instrument or chip.
Keep source-supported acquisition facts separate from any conditional
template preparation, primer selection or index cycles. Record the
source of each loading condition in the graph inventory.

### Checkpoint 10240 verify acquired reads and downstream processing

Use archive metadata at the scope explicitly supported by the matched
sample. Keep source-reported acquisition and computational processing
distinct from unresolved cycle masks and adapter geometry.

### Checkpoint 10260 revisit outstanding molecular and source gates

For the next follow-up pass, prioritize source evidence that could
resolve an unread reaction, missing visible sequence or uncertain
product. Scope existing handoffs to the source-reported recovered stock
and record the exact original needed before further reconstruction.

### Checkpoint 10280 check conditional views and visible native sequence

Identify whether the available sequence belongs to an actual reaction
on the selected route. Render source-qualified reference contacts as
such. Recheck the native diagram's publication gate independently of
whether the reference view contains known sequence.

### Checkpoint 10300 examine retained libraries and exact read scope

Verify that terminal acquisition consumes the selected preparation.
Represent a documented submission separately from any unread workup
or unresolved primer geometry. Keep data-analysis rules in the
sequencing plan and tie them to the reported acquired read.

### Checkpoint 10320 preserve acquisition evidence by preparation

Trace the selected retained library to the reported acquisition. Keep
conditions from separate preparation variants and archive-level
instrument labels out of the selected sample's physical handoff unless
the source connects them.

### Checkpoint 10340 record analytical results and actual source access

Distinguish a measured analytical aliquot from the information it
supplies about the retained library. Record the observed retrieval
result for blocked original Methods. Match deposited sample evidence
without carrying kit or sequence details beyond its documented scope.

### Checkpoint 10360 follow the cited reaction boundary

Use the original named procedural reference for the step it supplies.
Retain locally reported adapter orders and incubation settings, and
keep the remaining historical kit and product limits explicit. Trace
independent purified fractions through their actual cleanup inputs.

### Checkpoint 10380 distinguish molecular intermediates from physical transfers

Check whether a represented intermediate is isolated or occurs within
one reaction. Preserve supported geometry in a reference view when an
extra material transfer is unverified. Keep comparator-only QC out of
the physical route for the selected sample.

### Checkpoint 10400 preserve actual kit reaction boundaries

Trace the named kit stock through the enzyme treatment, selection and
subsequent workup. Show molecular intermediates without implying an
extra reagent dispense or isolated transfer. Keep instrument-specific
quality checks scoped to the documented guide revision.

### Checkpoint 10420 preserve combined fragmentation and end preparation

Trace each actual kit dispense and retain supported molecular intermediates
within the operation. When fragmentation, end repair and A-tailing
use one mixture, show one reaction and keep the blunt geometry available
as a molecular view.

### Checkpoint 10440 audit repeated kit stock across graph boundaries

When a kit stock acts within one published reaction, check whether repeat
graph edges imply a fresh enzyme addition. Represent the combined operation
with its distinct incoming charges and retain independent sample and
control populations through the downstream molecular states.

### Checkpoint 10460 distinguish reagent charges from physical recovery

Check whether a mix denotes a supplied stock or optional premixing of
separate components. Trace the component roles into one reaction. For
wash and purification steps, check that retained DNA carries its prior
molecular state and that the graph accounts for separated fractions.

### Checkpoint 10480 revisit source-blocked private graphs

Prioritize disabled entries with an identifiable source or model gap.
Verify publisher attachment identities and documented sample scope before
changing a private graph. Fix supported reaction boundaries where the
available original establishes them and retain the publication blocker
until the relevant source and visible molecular route can be verified.

### Checkpoint 10500 preserve capture and copying within an incubation

Trace the capture oligo and parental strands from the preceding state into
copying. Where one incubation includes priming and template switching,
preserve supported intermediate geometry without implying a second enzyme
charge or a material transfer. For IVT, check template and product polarity
and distinguish retained DNA from newly transcribed RNA.

### Checkpoint 10520 anchor PCR contacts to the source precursor

Check both primer names against the actual pre-PCR state. When a contact
requires a first copy, derive it on that daughter and keep the first contact
separate. Track primer, polymerase and nucleotide inputs without inferring
native sites from the indexed endpoint. Preserve independent parental
strands through amplification and qualify their recovery after cleanup.

### Checkpoint 10540 carry adapter-bearing material through workup

For ligation fallbacks, check which ends the original supports and which
come from a conditional kit comparison. Follow the actual adapter-bearing
state through conversion, cleanup and transfer. Keep kit buffers separate
from catalysts where the reference documents separate stocks.

### Checkpoint 10560 link finishing diagrams to retained material

Use the graph's retained substrate in walkthroughs and carry the known
interval through adapter addition. After nuclease treatment, keep
digestion products with the surviving library until a source-described
physical separation. Assign exact adapter ends only where the source
supports them.

### Checkpoint 10580 distinguish digestion from physical removal

Track two effects separately when a reaction changes one population while
the selected product survives. Carry the digest products into the next
workup. When the original describes simultaneous elution and enzyme
treatment on bead-containing material, show their shared reaction and
the later magnetic transfer.

### Checkpoint 10600 trace conditional contacts and acquisition

Derive primer footprints from the recovered physical precursor and the
declared primer stock. Identify any footprint that requires a copied
daughter. Carry verified duplex intervals into library preparation, and
keep the instrument acquisition distinct from stitching, trimming and
deduplication of the reads.

### Checkpoint 10620 distinguish run settings from read processing

Use the selected graph aliquot as the source for sequencing diagrams.
Label kit cycle schedules as recommendations when no study run is
reported. Carry the paired genomic or cDNA interval through extraction
and into PCR, leaving uncertain ends open. Record trimming or other
read processing separately from instrument acquisition.

### Checkpoint 10640 preserve barcode identity from the first copy to reads

Check barcode order against the original oligo and the documented
read direction. Carry source-supported identifier regions through the
representative copy, pooling and finishing states. Build the read
diagram from the retained loading material and preserve uncertainty
where the physical primer or acquisition setting remains open.

### Checkpoint 10660 retain companion material until physical cleanup

Route nuclease-damaged material and possible unincorporated primers
through the source's remaining mixture. Bind a verified contact to the
named amplifiable strand when several populations enter PCR. Keep gel
selection, DNA recovery, and analytical sampling distinct when the
original describes separate operations.

### Checkpoint 10680 check the cited reaction sequence and stock ownership

Where a published reaction diagram separates successive primer
extensions, trace the same initial reagent mixture between them.
Where the original names a stop and physical cleanup before index PCR,
carry co-present fragment populations to that workup and derive the
PCR input from the recovered aliquot.

### Checkpoint 10700 trace analytical stocks and preparative transfers

Check what the original sends into analytical wells and what continues to
the production route. Track shared assay stock before allocating its
reagents. Use the actual recovered strand and declared oligo in
downstream annealing and ligation views, with separate buffer charges
where the reviewed source assigns them.

### Checkpoint 10720 review disabled entries for restoration

Compare each private graph with the original methods, sequence tables and
directly delegated methods. Check visible sequence, source inventory and
molecular connectivity independently. Keep the actual unresolved precursor
or reagent named in the catalogue when a partial schematic stays disabled.

### Checkpoint 10740 trace publication blockers to the graph

Prioritize disabled entries with accessible original methods and a visible
sequence-bearing reaction. Where local contact checks leave a critical
production precursor unresolved, make that blocker explicit in the graph.
Use the cited kit revision to distinguish a reagent cocktail from
independently supplied oligos. Keep unspecified orders unassigned.

### Checkpoint 10760 use private previews to prioritize restoration

Use the presentation audit's restoration queue to find disabled entries
with qualifying sequence in a local preview and fewer recorded source
blockers. Rebuild stale previews and check the graph, selected route and
originals before restoring any entry. An empty recorded blocker list can
reflect an incomplete source inventory.

### Checkpoint 10780 check that source-qualified contacts reach the preview

Use the restoration queue after refreshing the relevant private previews.
Check whether contacts already represented by the model are reachable in the
preview. Display conditional first-copy and readout views with their source
scope. When a primer remains annealed through a subsequent operation, use
the retained complex as the primer-bearing material.

### Checkpoint 10800 cross-check restoration signals against graph gates

A bounded scan of 78 distinct disabled entries from checkpoints 10720 through
10780 checked the default wrapper-free graph when available. All 75 of those
graphs reported at least one publication problem. Direct inspection of the three
remaining graphs found two with graph publication problems. TSA-seq passes its
graph check and still fails the rendered sequence requirement. Assess each
blocker at its source locator. A single graph diagnostic can cover several
molecular gaps. Trace analytical material separately from the result that
informs loading.

### Checkpoint 10820 track elution and denaturation products through loading

Use the reported transfer to trace any primer that enters with the
recovered template. Show independent strand populations that remain
co-present after denaturation and any separately added control. Keep
the representative linked molecule identifiable through acquisition.

### Checkpoint 10840 distinguish stages inside one incubation from fresh additions

When the source puts primer alignment and extension in one incubation,
keep the actual stock contributions through both modeled stages. On
sequencing endpoints, display processing rules separately from deposited
read length and run cycles. Keep the remaining primer assignments explicit.

### Checkpoint 10860 carry measured production allocations into library reactions

When the original reports quantification before choosing a preparative
input, follow the analytical sample and the separately retained stock.
Use the reported allocation when it applies and leave unused material
explicit. Record source downloads separately from source review and
retain the unresolved historical reagent assignments.

### Checkpoint 10880 recheck cached-source gaps against the original publication

Look for the issue-version Methods when the protocol cache only contains
a manifest. Record the original section and the specific supplement or
vendor revision still needed. Use the reviewed printed route to separate
size selection, DNA recovery and sequencing submission.

### Checkpoint 10900 follow recovered originals through material transfers

Recheck entries after the defining article arrives in the source cache.
Record that access in the source review and preserve remaining
supplement-level requirements. Use original-backed input masses and
recovery conditions in the retained-material path.

### Checkpoint 10920 distinguish separate reactions sharing a reagent family

Trace independently treated input and enriched samples to their own
reagent contributions. For graph-only entries with a source-backed
partial route, build a private preview around the supported endpoint.
Check the visible sequence requirement independently of the preview build.

### Checkpoint 10940 trace retained reaction inputs and sample-specific preparation

When primers and nucleotides enter before a treatment or heat stop, carry
those contributions through the intervening reaction outputs. Introduce
fresh catalyst only at the stage specified by the original. Select one
source-supported preparation when a paper describes independent sample
branches and retain its preparation history in the graph.

### Checkpoint 10960 keep gel recovery and independent pooled populations visible

Distinguish gel selection from physical recovery when the source reports
both. Carry reviewed representative library intervals into pooling and
sequencing submission while leaving the actual index assignments open.
Render the handoff so the visible preparation reaches its documented
sequencing endpoint.

### Checkpoint 10980 derive selected products through reciprocal primer contacts

Where the source supports one primer contact on a retained reporter,
compute the reciprocal contact on the actual first copy. Carry the
resulting conditional product into the measured provider aliquot. Keep
the provider assembly and run requirements explicit. Recheck figure
locators when source descriptions differ across a paper.

### Checkpoint 11000 inspect sparse molecular views on published pages

Every current catalogue entry has appeared in a molecular-transition
ledger. Use the presentation audit to prioritize published workflows
with sparse sequence-bearing reactions, then locate the supported
material where a view drops out of the selected route. Preserve the
same modeled molecule through aliquoting and submission where the
source supports that handoff. Keep the outstanding source and geometry
requirements in the ledger.

### Checkpoint 11020 inspect available originals against specific blockers

Use the open-source inventory to find disabled entries with accessible
originals. Start with papers and attachments that can establish a reagent,
junction or reaction. Record the disposition of inspected analysis files
without treating them as proof that chemistry details were absent. If the
defining paper cites separate sources for different components, track each
dependency and keep the study-specific assembly open until supported.

### Checkpoint 11040 follow verified PCR copies into the displayed product

When a dated kit reference supports a local extension, derive the next
strand from the retained intermediate and the declared primer. Display
that representative product through cleanup and allocation. Keep native
primer assignments and occupied sites open where the original study
does not identify them. Verify pairing and feature retention at the
actual reaction output.

### Checkpoint 11060 distinguish a repair to end geometry from a restoration

Use the restoration queue as a starting point for inspecting the actual
private graph, visible sequence and inherited-source gates. A source
can establish complementary ends while the complete adapter order,
ligated paths and study primer identities stay unresolved. Keep those
steps and their publication implications separate in the ledger.

The restoration snapshot for this checkpoint found 211 disabled
entries whose existing private previews pass the visible-sequence
gate, 90 whose previews fail it, and 32 without a preview builder.
Use fresh builds before changing a status. For the first group,
prioritize a concrete graph or source blocker. For the second,
look for supported sequence in the retained reaction path. For
the third, establish a source-backed molecular route before
building a preview.


### Checkpoint 11080 inspect the remaining graph blockers directly

The disabled-graph inventory found 71 entries with one reported
publication problem and an existing preview that passes the sequence
gate. Read each remaining source item and its original before
considering restoration. One reported problem can describe several
unresolved parts of the preparation. Compare run metadata to the
defining paper before using deposited reads.

The same inventory found no disabled entry with both a passing default
graph and a passing visible-sequence gate on an existing preview.
Nine default graphs passed while their visible-sequence checks failed.
Rebuild those private previews and trace a source-supported sequence
through the selected reaction before considering a status change.

### Checkpoint 11100 show known local sequence on the selected reaction

For private previews below the sequence threshold, look for a recognition
site, primer contact or adapter supported on the selected reaction path.
Carry its known bases and strand polarity through the local transformation.
Unknown flanks may stay symbolic. Keep source and molecular blockers
open after a sequence repair until the rest of the publication check
passes.

A qualifying sequence in a separate validation or QC reaction gives
evidence for that assay. It does not settle unresolved production
library steps. Record where the first qualifying sequence appears and
check the selected production route before restoring a page.

### Checkpoint 11120 inspect the specific delegated workup

Identify what the named original establishes for the selected route.
Carry retained material through any documented physical separations.
A product-family guide can establish the order of workup stages while
leaving the study revision and buffer formulation open. Complete the
applicable library source review before analyzing matched public reads.

For the next pass, classify the first visible sequence-bearing reaction
by its role in the graph. The presentation gate currently checks visible
workflow diagrams without distinguishing production from validation.
Where an independent assay is the only qualifying diagram, inspect its
relationship to the production graph and document the outstanding
production evidence before considering publication.

### Checkpoint 11140 resolve source obligations on the production route

The refreshed 11120 inventory found four disabled previews with visible
sequence and a single graph finding. In each case that finding is a broad
source item. Treat it as a group of obligations. Record distinct unresolved
inputs, occupied contacts and run assignments where those require different
evidence. Cover only the obligations established by a reviewed original.
For routes below the visible sequence threshold, identify which steps have
source-backed local geometry before choosing the next repair.

Duplex-Repair confirmed a concrete false positive. Its only qualifying
sequence was a separate ddPCR footprint rendered as a workflow alongside
the clinical library graph. The footprints now appear as reference
states. For a shared checker change, carry provenance from graph paths
ending at a sequencing or construct output into rendered workflow markup.
A precursor supplying molecular material may qualify. An analytical
aliquot connected only through a measured condition does not establish
sequence on the retained material. Inventory custom and legacy renderers
before enforcing the marker. Include a regression for a visible assay
beside a sequence-free production path.

An offline comparison of the existing previews found 358 documented
pages with qualifying sequence under the standard Reaction workflow
heading and two qualifying only elsewhere. In both exceptions the
adjacent diagram presents production chemistry. meta3C shows the
custom adapter inputs and nCATS shows molecular details. Another 109
documented previews use custom or legacy headings. These counts are
a compatibility inventory, so the checker should rely on graph
material provenance and explicit diagram roles instead of headings.

The first verifier change adds an explicit reference marker to workflow
diagrams. Marked workflows remain visible and contribute to presentation
metrics. The publication check excludes them. The 5PSeq control workflows
exercise this marker, and a regression pairs a visible assay with a
sequence-free production workflow. Unmarked workflows retain their
existing behavior while graph-derived role coverage is audited.

The graph renderer now assigns that reference marker to paths whose
endpoint supplies only a condition or other noncontributing input.
Starting at the sequencing and construct outputs, it follows template,
structural, catalyst, selection, spike-in and self-primer ports to
identify production materials and reagents. The full site build exposed
CaBagE as a compatibility case because a prepared reagent contributes
to production through a catalyst port. The derived-condition fixture verifies that a sequence on the
measurement branch alone leaves the publication gate unmet.

### Checkpoint 11160 distinguish native contacts from reference sequence

Identify the first qualifying sequence from the designated diagram.
Then record whether the original assigns those bases to the actual
reaction material, a supplied reagent, or a conditional example.
Resolve source-backed contacts independently from the selected index
and physical acquisition. Use the catalogue page resolver when inspecting
previews so protocols with numeric names are included.

The first 11160 reviews surfaced three different kinds of qualifying
sequence. 5PSeq shows the ordered adapter in the native reaction.
AHARIBO shows a kit-supported regional interval on its RNA-seq route.
NanoNOMe shows an example of a reported GCG context. Record each basis
with the first reaction and keep its native precursor, ordered oligos,
and junction requirements independent of the visible-sequence result.

### Next pass use the checked source inventory to choose bounded reviews

Prioritize chemistry-relevant defining Methods, oligo tables and named
preparation documents that are available and still unread. Check manifest
identity and local availability before assigning a lane. The disabled
queue's available files are concentrated in three protocols after
resolving the AHARIBO duplicate, and many are downstream data tables.
Include published entries with unread chemistry-relevant originals.
Act-seq's linked adapter reference, SnapTotal-seq's publisher supplements,
and BID-seq's deferred worksheets are candidates for the next source pass.
Record downstream-only evidence separately from evidence for physical
library assembly.

### Checkpoint 11180 distinguish source access from inspection

Check the specific section relevant to the preparation. A publisher
file, a verified duplicate and a partial preview can establish
different things. For example, the ChRO-seq predecessor's PDF route
remains unavailable, while the publisher page scans expose the relevant
Methods. An accessible device drawing remains unread until its
geometry can be inspected. Record the retrieval and reading state
of each original separately from the molecular claims it supports.

### Checkpoint 11200 inspect the template entering the unresolved contact

For a conditional adapter or PCR footprint, trace what enters the
actual reaction and where the evidence stops. Preserve template
molecules in the PCR mixture, and describe recovery limits on any
selected product view. Independent input branches can share a
reference sequence without establishing the selected native adapters,
primer occupancy, or index for either branch.

For the next published-page pass, prioritize source-backed production
paths that contain both unavailable PCR and adapter ligation geometry.
A static call-site inventory finds 39 documented protocols with both
constructors in protocol-owned code. This is a candidate list. Trace
each call to its rendered and selected route, since some belong to
conditional comparisons, alternate branches or inactive helpers.

### Checkpoint 11220 follow both fallbacks on published workflows

Trace unavailable adapter and PCR geometry to the page's production
path. Determine which source supplies the input, end chemistry or
local contact before changing either declaration. When a named
procedure supports a physical recovery without resolving the native
oligo, retain that workup in its source scope and keep the molecular
contact open.

Two early 11220 cases establish different levels of evidence. PIP-seq
has one checked primer contact on the retained representative
tagmented duplex. DR-seq has checked local contacts on both strands
for one physical P3 primer species. Preserve the remaining
second-end or product limitations even when those local checks
replace an unavailable-geometry declaration.

### Checkpoint 11240 review remaining published dual-fallback paths

Continue down the published inventory for routes with unresolved
adapter ligation and PCR geometry. Trace the selected substrate
through its native workup. Keep a later kit guide scoped to its
documented reagent, local end geometry or operation program.
Document study-era contacts independently from that comparator.

Use the graph as a second screen for the static list. The runtime
inventory traces selected sequencing outputs to their preceding
reactions and records the step IDs for unavailable PCR or adapter
ligation geometry. A conditional geometry attached to a production
step still needs source review. Reusable reference helpers and
condition-only analytical branches stay outside this inventory.

### Checkpoint 11260 prioritize repeated PCR fallbacks

Trace each PCR fallback to the retained input and selected output.
Use source-supported local contacts when the retained material supplies
their sites. When the geometry remains unavailable, distinguish the
reagent assembly, thermal phases and transfers from unresolved product
claims. Carry the original aliquot through those operations without
assuming extra supplied doses.

The two dedicated published passes reviewed 34 of the 39 protocols
identified by the dual-fallback inventory. Continue to track the
remainder alongside the repeated-PCR review. For a PCR fallback with
intact aliquot provenance, distinguish a missing native priming
contact from separately resolvable inputs, thermal programs and
sample-to-run assignments.

### Checkpoint 11280 verify distinct PCR programs

A single preparation can contain PCRs with different primer stocks,
sources and functions. Attach each source-reported program to the
specific aliquot it treats. Keep a qualitative or regional primer
contact separate from any unverified native amplification geometry.

### Checkpoint 11300 review carried reaction chemistry

Track reagent contributions from assembly through each subsequent
stage in the same vessel. Use the vendor source for the named stock
and qualify its revision. An unchanged reaction mixture can feed a
new thermal program while the contacts on its native template
remain unresolved.

### Checkpoint 11320 verify contacts on the incoming molecule

For each repeated PCR fallback, first trace the retained strands
through the preceding cleanup or transfer. Establish a single contact
only when the source identifies the primer and its complementary
site on a strand of that incoming material. Keep a contact on a
representative sequence in a conditional view and record the
specific missing evidence for the actual precursor.

For a mixed aliquot, a strand-specific check can establish a contact
on one carried class while keeping the other classes and the opposing
primer open. TEA-seq and snapTotal-seq provide examples. In parallel,
check whether disabled entries can be restored by recovering a cited
original or closing a specific reaction or sequencing handoff gap.
Re-run the publication gates before changing catalogue status.

Refresh the fallback inventory from the current models and use the
most recent ledger scope when choosing candidates. Give older reviews
priority when fallback counts and source access are comparable.
For a disabled entry, prioritize its recorded publication blocker
over a higher count of incidental fallbacks.

### Checkpoint 11340 close a source-backed section at a time

For private graphs with large source-inventory gaps, select one
connected section and review its inputs, reactions and retained
product against the defining source. Attach evidence where the
source supports the local model. Record revision discrepancies and
leave publication blocked while required sections remain open.

### Checkpoint 11360 prioritize the last publication blockers

Start with disabled models whose remaining publication diagnostics
point to one original or one molecular handoff. Confirm the cited
edition and the matching preparation before using a comparator.
Continue broader section reviews alongside these restoration attempts.

### Checkpoint 11380 verify upstream transformations and downstream reuse

When a PCR fallback depends on a generated primer-facing interval,
trace both the upstream source oligo and the physical copy that
reaches PCR. Verify the supported local contact against those
independently derived inputs. Continue source and visible sequence
checks on disabled entries with a plausible repair.

### Checkpoint 11400 separate first-copy and continuing PCR geometry

When the first extension changes primer access, review the founding
and continuing reactions separately. A verified daughter duplex can
support both continuing contacts even when only one founding contact
is established. Carry the retained daughter into downstream workups.

### Checkpoint 11420 inspect isolated fallbacks

Include older protocols with a single fallback. A sole unresolved
ligation or PCR can still block a connected sequence diagram.
Compare its actual substrate with the cited reagent order before
assigning ends, and verify the retained product through recovery.

### Checkpoint 11440 trace ligation geometry and physical recovery

Prioritize remaining ligation fallbacks. Check the actual donor
and recipient orders, polarity and modifications before representing
a selected bond. Carry known substrate ends through the reaction
and workup when the seal remains unresolved. Compare kit revisions
within their documented scope.

### Checkpoint 11460 rank reachable ligation fallbacks by evidence

Use the sequencing graph to identify which unresolved reactions
feed a reported library. Treat repeated aliquots of one reaction
as a shared chemistry question when choosing candidates. Prioritize
originals that can clarify the donor, the selected acceptor or a
local seal. Keep separate routes and conditional kit references explicit.

### Checkpoint 11480 distinguish splint annealing from sealing

Where two printed oligos establish a paired window, compute that
window independently of any covalent join. Carry the annealed
recipient into the reaction that uses it. Continue examining
published and disabled routes whose donor or end chemistry can
be resolved from their own originals.

### Checkpoint 11500 target remaining publication gates

Recheck disabled graphs and visible reactions together. Start with
entries where one remaining diagnostic has a concrete source lead
or a model repair supported by the defining method. Treat broad
diagnostics as groups of unresolved requirements. Change status only
after the complete publication checks pass.

### Checkpoint 11520 identify the next decisive source

Prioritize original-linked library or sequencing methods where one
specific document, revision or image can change the model. Record
the remaining requirements individually when one graph diagnostic
covers several claims. Reuse earlier access and source-review
records when they establish the same source identity and scope.

The open-sources report lists uninspected relevant checklist items.
Also inspect the source review’s pending linked targets before
clearing the cited-method prerequisite for public-read analysis.
A linked supplement can remain unread after its parent article
has been checked.

### Checkpoint 11540 follow original-linked targets

Use the checklist export alongside pending linked targets. Prioritize a
delegated library preparation or instrument method with a resolvable
locator and a specific effect on the selected molecular route. Record
inspection or concrete access failure against the applicable original.

### Checkpoint 11560 resolve known sequence at the reaction boundary

For disabled pages that lack visible sequence, seek a printed or
independently verifiable oligo interval on an actual reaction input
or product. For published pages, check that the source-supported
interval survives to the step that uses it. Keep plausible reference
sequences conditional on the source's kit and version evidence.

### Checkpoint 11580 verify missing private previews

Distinguish a missing catalogue-resolved preview from a rendered
reaction that has no qualifying sequence. Start with safe existing
graphs that expose a usable renderer or source-backed reaction.
Verify the actual private page through its protocol entry point and
record its remaining source and publication requirements.

### Checkpoint 11600 verify individual PCR contacts

Inspect unavailable PCR geometry on real production paths. Where an
original identifies a usable primer and retained strand, verify that
local contact and follow any supported copied region. Keep the
opposing site and product assignment open where the evidence leaves
them unresolved. Record each source requirement independently.

### Checkpoint 11620 rank sequencing-path PCR gaps

Walk backward from actual sequencing terminals through molecular
inputs and deduplicate by graph and step. Use the resulting
unavailable-PCR inventory to select source-positive candidates,
prioritizing production contacts with identifiable strands and
primers. Treat counts as model inventory and check the original
source for each selected route.

### Checkpoint 11640 test source-known contacts on retained material

Refresh the sequencing-path inventory after the checked replacements.
Start with steps where the source identifies at least one primer and
a molecular interval that should survive into PCR. Check the source
and the actual input together. Use a conditional comparison for
known reference geometry when the study's input remains unresolved.

### Checkpoint 11660 trace founding copies across PCR boundaries

Prioritize unavailable steps where a source-known primer can be
checked on the actual first-strand or intermediate PCR product.
Where the copied interval is supported, carry it into the next
reaction and track library identifiers in the resulting material.
Keep uncertain native contacts and product assignments explicit.

### Checkpoint 11680 check how the opposite PCR site is created

Focus on strand-asymmetric production inputs. If a checked
first copy provides the opposing primer site, derive that site on
the copied strand and verify it independently. Where a blocked
end, gap, or discontinuity leaves copying uncertain, bound the
supported contact or copied interval and record what remains open.

### Checkpoint 11700 resolve evidence that can change the protocol graph

Join the open-originals report to the sequencing-path PCR inventory.
Prioritize an accessible original when its primer or intermediate could
establish a native contact, remove an unsupported handoff, or let a
disabled protocol clear its publication checks. Keep existing reference
comparisons as scoped evidence. When an original can only supply another
comparison for the same unresolved preparation, move to the next candidate.

The sequencing-path inventory also reaches diagnostic steps that affect
selection while carrying the eventual library template through unchanged.
Before prioritizing a PCR fallback, identify which product reaches the
library and whether the PCR creates, modifies, or merely coexists with it.
Check the source's supplement inventory before opening files. A result
table or device drawing can settle its own review disposition while
leaving the production PCR evidence open.

### Checkpoint 11720 reassess disabled protocols close to publication

Start with disabled graphs that show a sequence in a visible reaction and
report a single remaining source item. Read the underlying requirement
and check which parts of the production route it covers. A single item
can represent several missing originals or molecular relations. Promote
only after the whole requirement is accounted for and the graph, rendered
page, catalogue entry and public index all pass their checks.

### Checkpoint 11740 recover delegated originals through alternative archives

Prioritize publication blockers that name an original but have no
readable copy. Check university repositories, public archives and
author copies for the exact document and version. Validate the file
and record its provenance before opening the relevant sections.
Record a thesis or successor protocol under its own identity, with
the evidence that limits transfer to the study. If the original
remains inaccessible, keep the exact locator and the open requirement.

### Checkpoint 11760 check evidence that resolves the remaining native interval

Follow the exact procedural dependencies before chasing another model
comparison. Where those originals are all reviewed and a native sequence
or junction still lacks evidence, identify a matching public run and
check its acquisition and trimming metadata. A bounded read check can
support a sequenced interval when the run identity and orientation
agree. Keep the physical stock and full junction unassigned unless the
evidence supports them.

### Checkpoint 11780 resolve the missing visible sequence in production steps

Refresh the disabled preview inventory. Prioritize protocols whose
graph passes and whose page fails the visible reaction sequence gate.
Trace a reported oligo or retained sequence through the actual production
step, then check the rendered reaction at the normal publication entry
point. Where the source supports only a conditional comparison, record
the exact gap that prevents attaching those bases to the native step.
Compare the graph's recorded source requirements with the actual review.
If the graph passes while a required original remains unread, register
that source item and retain the publication hold.

### Checkpoint 11800 repair recurring PCR fallbacks from the upstream material

Rank repeated production fallbacks by their shared precursor and source
scope. A plate can repeat the same unresolved reaction across many
aliquots. Verify a supported contact on the retained molecular class
once, then use that check wherever the graph carries that class into
independently allocated reactions. Preserve distinct sample, well and
branch choices. Report both the protocols improved and the affected
reaction paths.

### Checkpoint 11820 verify pooling and the next molecular input

Review sequencing-path pools fed by repeated production reactions.
Use the transferred products to derive the pool view and keep any
untransferred material explicit. Trace the selected pool into the next
reaction and check whether it retains an established primer contact,
end, or identifier. If the source supports only a local or conditional
view, record what that view establishes and which evidence is still
needed for the physical pool.

### Checkpoint 11840 verify what a delegated preparation supplies to a pool

Follow pools that enter a second capture, PCR, IVT or library handoff.
Check the cited source's prepared intermediate and the local preparation's
changes before replacing an anonymous peer input. Carry stable features and
checked ends through the transfer when those are established for the cited
version. Keep another contributor as an explicit class when its identity or
preparation is unassigned. Record the original and sections that establish
each contributor, and retain an open source item where the evidence is
incomplete.

### Checkpoint 11860 revisit disabled protocols with a named preparation

Rank disabled previews with an identified, retrievable preparation
source and a concrete missing sequence or junction. Look for a reported
oligo that can be carried from the cited input or stock into a visible
reaction. Where a period kit guide provides only a comparator, preserve
the difference in version and scope and record the next source required
to establish the native preparation. Recheck both publication gates
before changing catalogue status.

### Checkpoint 11880 replace compound fallback steps from the cited order

Inventory named fallback steps on the production route. Prioritize
compound library steps whose original gives a concrete reaction order,
physical allocations or a retained product. Split those operations at
documented material changes, carry the retained state into the next
step, and give unresolved chemistry its own evidence requirement.
Keep any protocol disabled until its visible reaction and source
requirements both pass.

### Checkpoint 11900 check what prepares the first amplifiable strand

Rank production fallbacks at the boundary between a documented ligation,
tailing or template switch and the first amplification. Trace the retained
strand, any source-known free stock and the primer used for the first copy.
Use the cited original to place handling steps that affect which molecules
are carried forward. Keep an unresolved boundary when the reaction order
or native primer footprint is still open, and state what evidence would
allow a stronger check.

### Checkpoint 11920 follow the checked copy into indexing

Start where a production reaction checks one local primer contact but
the indexed library is still introduced as an independent reference.
Trace the source-supported interval and identifiers into the next
cleanup, sampling or PCR. Verify the indexing contact on the retained
input if the source identifies it. Keep the actual acquisition cycles
and physical index geometry separate when only one is established.

### Checkpoint 11940 check which library reaches acquisition

Review sequencing nodes that still refer to a standalone endpoint after
the graph models production, cleanup and loading. Trace the selected
library into the acquisition plan and retain distinct sample, control
and peer-library contributions. Check primer landings only on the source
scope that establishes them. Use the original run description for
cycles and indexes where its sample and preparation match.

### Checkpoint 11960 carry library identifiers through physical selection

Review documented and disabled graphs where a cleanup, capture or
allocation produces a fresh library view with different or missing
identifiers. Check which source-defined barcode, UMI or sample index
has already been installed on the selected molecular class, then carry
that feature through the actual retained branch. Keep peer libraries
independent and leave acquisition unassigned where no source describes
the matching run.

### Checkpoint 11980 verify missing strand ends at a retained reaction boundary

Use the unresolved-geometry inventory to prioritize named end repair,
tailing, opening and ligation steps that already identify the retained
molecule. Add the source-established end polarity, pairing and chemical
state to that actual input or output. Keep unknown interior bases
symbolic. For a recovered molecule or pool, trace the checked end to
the next operation before assigning a contact there.

### Checkpoint 12000 preserve known ligation substrates through attachment

Checkpoint 11980 showed that the receiving molecule can often be drawn even
when the ordered adapter or sealed junction is unresolved. Start this pass
with source-identified receiving ends on that boundary. Trace any identifiable
strand segments and added terminal bases into the retained ligation product
where the evidence supports their retention. Preserve conditional kit or
single-contact comparisons as scoped details. Close a full ligation geometry
claim only when the reviewed materials establish the matching partner and
contact. Record the unchecked stock, occupancy, or seam in the round ledger.

### Checkpoint 12020 check the intended cohesive partners

SPRITE showed three false pairing warnings. The marked recipient belonged to
the new tag's outgoing arm, while the correctly paired prior tag was drawn
in a separate local view. The converse failure is possible when one match
among several marked groups hides an unresolved or incompatible target.

Allow a cohesive geometry to declare which adapter end contacts which
substrate end. Check those pairs independently and require each declared pair
to support a positive compatibility result. Keep group-level alternatives and
conditional references scoped to their own evidence. Migrate ambiguous
multi-view reactions first and preserve existing behavior for unmigrated
geometries. Record when a local match leaves later outgoing ends or covalent
sealing unresolved.

### Checkpoint 12040 verify simultaneous contacts and distinguish alternatives

Continue migrating cohesive views that combine several marked ends. Start
with steps such as scSPRITE and CODEC where a valid pair can mask an
unresolved companion pair. Make each source-established required contact
explicit, and keep conditional configurations and alternative adapter
members separately scoped. For a degenerate end, show the selected class
and retain the individual sequence as unresolved. Keep the compatibility
result limited to the specified contact and the molecular precursor shown.

### Checkpoint 12060 carry the checked strands into ligation products

Start from cohesive reactions whose local contacts are already supported but
whose displayed product or companion view rebuilds the substrate from
independent placeholders. Derive the local product from the retained
recipient and actual named adapter strands when the evidence supports the
join. Keep separately drawn windows where they help explain a contact, and
identify their source substrate. If the recipient or register remains
unresolved, preserve the available precursor and donor in the reaction
without assigning a full junction.

### Checkpoint 12080 isolate supported operations around compound fallbacks

The current production inventory contains 379 explicit unmodelled
transitions. Prioritize compounds whose defining or delegated original
separately establishes a material handoff, processing step, or allocation.
Draw the actual carried material on both sides of any supported physical
operation. Keep a molecular fallback on the smallest unresolved step and
name the source needed to close it. If the original leaves the order or
identity unresolved, retain the physical interval and the scope of any kit
comparison without extending it to the native route.

### Checkpoint 12100 revisit disabled protocols with a named original

Use the open-source inventory to prioritize a specific unread or unavailable
original that could resolve a publication blocker. Look for an independent
access route that preserves the original revision, then inspect the relevant
procedural sections before changing the graph or source-review record.
Try a source-backed repair and recheck all public gates before changing
catalogue status. Keep unmatched read deposits outside this pass until the
cited sequencing methods have been reviewed.

Build the current documentation after the protocol edits. A computed note
can call a molecular helper directly, so a rendered protocol preview alone
does not exercise the note.

### Checkpoint 12120 test concrete publication gates

Use the current disabled graph diagnostics and rendered steps together.
Prioritize cases with a source-backed route to closing a named gate.
For sequencing acquisition, trace the native library to its matched run
and distinguish read-length metadata, trimming and actual index-read
roles. Close a reactor or primer gate only when the reviewed oligo and
retained precursor support the contact. Leave the protocol disabled
where any mandatory source or molecular gate remains open.

### Checkpoint 12140 reconcile read originals with the remaining model gates

The source inventory identifies 114 disabled, in-progress entries where
the listed relevant originals are marked read and no separate linked
target is recorded. Use that list as a triage queue. First verify which
sections the recorded readers actually inspected and whether the list
covers the selected preparation. Prioritize a specific retained molecule,
primer contact or acquisition fact that can close a model or inventory
gate. Record any newly identified source dependency before considering
public reads. Preserve the outstanding checks on source identity, scope
and publication when the reviewed facts resolve only part of the gate.

### Checkpoint 12160 attach reviewed methods to the exact graph operations

Prioritize source-rich disabled graphs with many uncovered inputs or steps.
Re-read the original sections for the selected route and document which
operations and inputs they establish. Record contradictory printed values,
unchecked source alternatives and unverified geometry as distinct remaining
limits. Recheck the production and visible-sequence gates after the
inventory repair, and preserve the publication hold if either stays open.

### Checkpoint 12180 trace source-backed sequence into visible reactions

Start with the seven disabled previews from checkpoint 12160 that fail the
visible-sequence check. Trace each candidate sequence from its original and
its physical graph input to the rendered reaction on the selected route. Repair
the graph or rendering where that chain is supported. A reference-only oligo
or alternate preparation cannot satisfy the gate. Record any other publication
holds separately before considering a status change.

### Checkpoint 12200 resolve source inventory at supported reaction boundaries

The visible-sequence pass repaired two diagrams. Most remaining sequence
holds require specific stock or junction evidence. Return to high-count
source-inventory findings where reviewed originals support concrete
operations. Group fixes by the exact source section and the material
path it establishes. Record known stage boundaries independently of
unresolved adapter sequences, geometry and publication status.

### Checkpoint 12220 verify physical QC allocations and remaining routes

Use the graph verifier's terminal-type findings to check analytical material
at its actual split. Type a QC aliquot from the modeled allocation and check
that its retained counterpart still feeds the production branch. For the
rest of the batch, prioritize nearby source and molecular gates that a
bounded check of the selected original can resolve.

### Checkpoint 12240 verify primer contacts on retained precursors

Revisit protocols where the final named gate includes uncertain library
geometry. For each unresolved PCR, inspect the actual retained precursor and
the reviewed primer stock. Add a verified regional or single-strand contact
only where the source and retained material establish it. Record the
specific missing contact or kit identity when the published method warrants
only an amplification step.

### Checkpoint 12260 trace evidence through actual isolation and copying steps

Prioritize molecular intervals established on an input or first daughter
whose identity becomes ambiguous after isolation, copying or pooling.
Carry the interval through only the documented material handoffs, preserving
its strand and index identity. Check source-described independent
preparations separately and keep the remaining native geometry open.

### Checkpoint 12280 resolve named kit and source-version dependencies

Use the outstanding source review and graph requirements to select cases
with an identified original, revision or documented cross-reference.
Check the source used by the selected experimental route and separate its
local exceptions from vendor defaults. Fix source-qualified geometry or
physical handoffs where the original establishes them. Record the concrete
access, applicability or sample-assignment limit for partial results.

### Checkpoint 12300 verify cleanup and neutralization interfaces

Prioritize compound placeholder steps and unresolved transitions where the
paper gives a definite wash, neutralization, separation or transfer.
Identify whether the step changes the retained molecule, changes its
mixture, or allocates a different physical fraction. Carry known geometry
through compatible operations and leave the unsupported conversion or
composition as a specific remaining limit.

### Checkpoint 12320 preserve known termini on partially assigned molecules

Prioritize retained DNA for which the source establishes strand count, end
polarity, phosphorylation or a local junction. Keep these properties
through the next documented workup or reaction. Where only some bases are
known, draw the occupied interval or physical end with the actual retained
substrate and leave the rest as paired or unpaired unknown sequence.

### Checkpoint 12340 trace identifier roles from reagent to physical library

Prioritize defined barcode and UMI intervals that become ambiguous
during copied-strand assembly, independent branch allocation or pooling.
Trace each assignment from the source-qualified stock through its actual
daughter or retained original. Keep exact identifier roles and unresolved
members distinct, and align publication notes with the modeled state.

### Checkpoint 12360 revisit less recently updated catalogue entries

Prioritize entries with little recent implementation work and a concrete
source or model gap. Investigate the original before changing a graph.
Where a note-only record has enough published evidence for the selected
route, implement and verify a source-qualified schematic. For an existing
graph, target the earliest missing physical material transition or a named
source dependency that can be resolved. Preserve the publication gates.

### Checkpoint 12380 verify the remaining library or acquisition requirement

Select protocols with a concrete final source or molecular requirement.
Check whether the latest reviewed originals already close part of it and
whether a specific reachable original can resolve the rest. Distinguish
index positions, instrument cycles and processed read lengths using the
matched preparation. Verify the whole publication gate before changing
status and record any surviving blocker by its actual source or geometry.

### Checkpoint 12400 audit unresolved PCR geometry on published pages

Return to published schematics that still invoke PCRGeometry.unavailable.
Check whether each use represents a missing stock or precursor assignment,
or whether the actual retained material supports an already known local
contact. Repair the molecular model and published annotation together where
possible. Recheck the public preview and preserve the source limit when a
complete primer pair or product remains unproved.

### Checkpoint 12420 prioritize fallback instances in built graphs

Use the runtime inventory of documented graphs to prioritize PCR steps
that actually retain unavailable geometry. Start with protocols containing
several related fallback steps. Verify each input and identify whether
earlier synthesis or capture established one of its contacts. Repair the
affected operations and recheck the published output, keeping independently
prepared aliquots separate and preserving genuine unresolved source limits.

### Checkpoint 12440 trace priming intervals across preparation steps

For each named later primer, trace its candidate input bases through the
preceding copying, end installation and selection reactions. Check the
contact on the actual retained molecule or a source-qualified strand
within it. Preserve mixed originals and copies when the method carries
both. Use the existing local geometry types for verified contacts and
record upstream evidence gaps when the placement is only conditional.

### Checkpoint 12460 prioritize opaque transitions on the sequenced route

Use the built-graph inventory to prioritize opaque steps and unavailable
ligation geometry on the structural ancestry of sequenced products. Start
with steps that compress named source operations into one boundary.
Replace them with the supported operations and carry the actual input
through each step. Preserve local ligation geometry and record unassigned
bases or contacts at the operation where they matter. Escalate a source
hold only after checking the relevant procedural references.

### Checkpoint 12480 distinguish retained ligation boundaries from kit references

Keep prioritizing biological library transitions on the sequenced path.
For each named kit, check the exact product and revision before borrowing
a local end or joining geometry. Carry an established substrate end
through upstream repair or cleavage, and independently trace adapter
attachment, selection and cleanup. Use conditional source comparisons
where the molecule, donor, or kit revision remains unassigned.

### Checkpoint 12500 test the exact source holds

Prioritize source records that identify a specific unresolved original.
Open the cited version, compare its contents with the publication
blocker, and repair the actual reaction when the evidence supports it.
For disabled entries, run a clean private preview and both publication
gates before a status change. Where an original still cannot be reviewed,
record the verified locator and the access outcome. Keep independent
absence review and original-source requirements intact.

### Checkpoint 12520 verify remaining publication findings against original sources

Start with disabled previews that build, have visible sequence, and report
one outstanding graph finding. Read the corresponding source item and
the original materials before deciding whether it can be closed. Split
compound findings by the physical operation or evidence they concern.
A single graph finding may hide several unresolved steps. Use a fresh
preview, the normal graph contract, and an independent source check for
any proposed restoration.

### Checkpoint 12540 verify complete selected paths and explicit limits

Give priority to unresolved publication findings that have ceased to
describe the current model. Re-read the selected source route and
delegated originals to identify which operations, molecular joins and
acquisition roles they establish. Close a finding only when its required
scope is modeled and verified. Keep run-specific unknowns, conditional
contacts and other preparation branches visible at their actual scope.
Require independent review and a fresh public-contract check before
any catalogue restoration.

### Checkpoint 12560 check the strongest restoration candidates against current evidence

Use fresh graph and visible-sequence results to find disabled entries
with a modeled route and a single, narrow remaining source finding.
Read the exact named original and its applicable delegates before deciding
whether the source finding covers a missing operation or records a
run-specific uncertainty. Resolve the physical gate first. On restoration,
verify catalogue status, reviewed search facets, the public link and the
rendered output together.

### Checkpoint 12580 distinguish scoped evidence from unresolved implementations

Refresh each candidate’s graph and catalogue status before selecting it.
For a delegated platform description, verify which contact, operation
or acquisition setting is supported for the selected study. Scope any
predecessor mechanism to the evidence that transfers. When a single
finding contains several dependencies, identify the exact original for
the next pass and retain any independent publication blocker.
### Checkpoint 12600 trace the earliest unresolved material handoff

For each candidate, identify the first unresolved physical handoff on the
selected route. Revisit the primary original or named delegate that can
settle it. Where two or more downstream steps use the same material,
carry the source-backed state and its known ends into each actual
aliquot or operation. Verify a fresh preview and record outstanding
acquisition separately when it lacks evidence. Prioritize a dependency
that can change the graph or publication decision.

### Checkpoint 12620 verify the stock or delegate that limits the next step

Exclude the last three checkpoints unless a newly retrieved original
can resolve a recorded blocker. For each selected route, name the
specific stock, precursor, or procedural section that constrains the
next reaction. Confirm which parts of an inherited recipe apply before
making a graph change. Keep precise locators for deferred originals
and verify any uncovered contact against the product that uses it.

### Checkpoint 12640 reopen older unresolved fallback cases

Use the most recent checkpoint per protocol to identify fallbacks that
have received less recent review. Confirm the live model and eligible
source route before selecting a candidate. Prefer evidence that narrows
an unavailable operation to a specific physical contact or a verified
material transition. Rerun the affected schematic and keep genuinely
unresolved native inputs as explicit publication findings.

### Checkpoint 12660 verify scope for protocols with multiple graph findings

Separate missing reviewed-scope entries from missing chemistry. Read
the original method for the selected branch and explicitly tie each
supported stock or operation to its source. Where the source establishes
the incoming material, propagate that state into subsequent reactions.
Keep uncertain contacts and absent sections open, and compare the
publication findings of the revised graph with the starting graph.

### Checkpoint 12680 follow the earliest open source dependency

Use the live publication findings and the most recent ledger to select
preparations with a concrete missing link to an original source. Trace
that dependency into the first affected reaction and its downstream
material. Carry forward known sequence and geometry where supported.
For an unresolved source, record its locator and retrieval result so
a later pass can resume from that original.

### Checkpoint 12700 verify handoffs in published and disabled routes

Include both published protocols with unresolved model fallbacks and
disabled protocols with accessible original evidence. Check each published
route through its normal renderer and publication verifier. For a disabled
route, rerun the visible-sequence gate and retain the precise reason for
each unresolved source or geometry finding. Give priority to a repair
that changes what readers can verify in the depicted reaction.

### Checkpoint 12720 check source-qualified contacts and physical inputs

Use the original and applicable predecessor to test where an apparent
molecular continuation is actually a new stock, a retained fraction,
or a copy in the same reaction. Prioritize a verified contact or
molecular handoff that can replace an opaque step. Record remaining
native inputs and test the publication contract of documented routes.

### Checkpoint 12740 narrow contacts on the actual incoming material

Where a fallback hides a known paired interval or controlled handoff,
trace the source-declared substrate into the reaction. Use explicit
contacts for the portion checked on that substrate. Keep regional or
conditional references scoped to the precise material they describe.
Verify the displayed downstream product and record the next original
source required for any remaining native assignments.

### Checkpoint 12760 verify retained ligation substrates and mixture fates

Review the reported input and reagent endpoints before any ligation
or other joining reaction. Carry the retained preparation and the
source-supported contact through each subsequent handoff. Distinguish
recovery of an actual fraction from which molecules are shown within
it. Verify source-local assignments and leave unresolved native ends
explicit in the graph and ledger.

### Checkpoint 12780 prioritize source-review dispositions

The catalogue has 839 distinct first-pass ledger entries. The live catalogue
contains 470 documented sequencing protocols, 33 construct endpoints, four
assays and 332 disabled entries. The source verifier reports 22 reviewed
protocols, one accepted missing-information claim and 815 reviews in progress
or blocked, with one entry pending a review. Use these separate counts to
track work remaining.

Take the next batch from the live open-source list. Prioritize a specific
accessible original that can close a disabled protocol's publication blocker
or an unresolved source assignment in a published protocol. Reconcile what
each source establishes with the graph and its publication gate. Count an
unavailable original as a retrieval blocker and revisit it when there is a
new retrieval route. Where the source is available but its role is unclear,
check the relevant sections and record the disposition. Recompute the queue
after each checkpoint and record which blockers were cleared and which
schematics, if any, were restored.

The batch reduced the count of relevant available or unread source rows
from 94 to 89. The RiboMethSeq version of record and the two Smart-seq2
originals cited by Stapleton were checked. Eight published routes and
twelve disabled routes built as local previews. Four private routes still
failed the sequence gate. No catalogue status changed.

### Checkpoint 12800 resolve procedural source candidates

Start with available or unread originals whose disposition could establish a
specific library primer, reagent, boundary or sequencing assignment. Check
product numbers, dates and applicability before moving a source to read.
Use current publication findings to select disabled routes for which an
exact primary source has a new retrieval route. Check the source inventory
and visible sequence after applying a supported change.

### Checkpoint 12820 test the remaining publication blockers

Rank disabled protocols by actual graph findings and the fresh visible
sequence gate. Open each named original or locate the existing verified
copy. For a route with one finding, distinguish a missing graph transition
from evidence that the paper and its procedural sources still leave open.
Rerender before considering a status change. Recheck the CEL-Seq workflow
and the user-flagged chromatin protocols alongside the disabled cases.

The triage scan can count findings on private graphs. A single unresolved
source item can still cover several missing operations or readout details.
Use the sources and graph together to decide whether it can be closed.

The scan produced 332 disabled entries. Fifty-two passed the sequence
gate and had one graph finding. Six had zero graph findings and failed
the sequence gate. No disabled entry passed both checks in that scan.
The sequence result comes from the current local private preview when
one exists. Rebuild the selected preview before using it as evidence.

### Checkpoint 12840 re-audit gaps with explicitly inferred models

Reopen previously audited routes whose schematics omit an adapter, primer,
index, junction or physical transition. Start with one-finding disabled
routes and published schematics with a concrete missing sequence. Inspect the
last ledger and current graph for the exact question, then review the
defining and cited procedures for the selected preparation.

Prefer a bounded check of the matching public raw reads if it could
distinguish candidate intervals. Record the matched run and trimming
information, the exact subset, and the result or concrete blocker. Update
the workflow for the interval or transition the evidence supports, mark
the inference visibly, and document its basis and limits. Source-backed
conditional models can show the checked part of a route whose actual
assignment remains open. Restore a disabled entry when the revised page
passes the ordinary source, graph and visible-sequence checks.

Keep a per-protocol disposition in the checkpoint ledgers and continue
through the catalogue gap queue. The earlier first passes determine the
starting inventory. They do not count as this re-audit.

Use `tools/audit_protocol_sources.py --open-sources` for direct source
dependencies and `tools/audit_protocol_presentation.py --include-unfinished
--restoration-queue --format tsv` for visible gaps on locally built pages.
Read a ledger and the live `publication_problems()` for each candidate
before assigning it to a batch.

### Checkpoint 12860 verify local contacts and carry them to the readout

Select gaps with a concrete candidate sequence or a missing carried
strand. Trace the selected material across the next copy, cleanup and
sequencing handoff. Check a matching archive subset when the cited
library sources have been reviewed and the reads reach the question.
The eTIPb mate subset resolves an external read-through interval as well
as supporting the modeled internal junction. In ID-seq, archive read
statistics instead distinguish deposited record lengths from the
instrument and biological read assignments.

User-reported public diagrams receive a parallel focused pass. Use the
ordinary rendering and sequence gates before publication. Test declared
duplex pairings in the workflow SVG and preserve visual group boundaries
for independent molecules.

### Restart presentation review after checkpoint 12860

Use the revised scMNase-seq page as a worked example. Generate a fresh
ranked inventory from the built site with
`python3 tools/audit_protocol_presentation.py --site _site --format tsv`.
Seed the first 20 with reported examples that still need a first-view
check, then rank published pages by visible supplementary material and
missing or unfollowable library sequence. Inspect each default page
without opening disclosures. Verify that a reader can reach the readout,
follow the same material through the important library reactions, and
identify any inferred fixed bases, sample indexes or unassigned regions.

Move duplicate prose, procedures and detached detail off the default
path. Fix an unsupported or sparse sequence by reviewing the applicable
originals and matching public reads where they answer the concrete
question. Rebuild the page and verify the default view before recording
the result. Start a new ledger for this pass. Prior chemistry work and
its source records remain inputs to the review. Continue through the
public catalogue, then revisit disabled routes whose remaining gaps can
be repaired under the same standard.

### Checkpoint 12900 compare the default views after the shared disclosure change

The first published batch includes user-reported examples and early
candidates from the rendered-page inventory. Review a linked family
together when its pages share a builder. Record whether each public
readout and the molecular steps that explain it remain visible.

A production workflow can use a separate prepared contributor field.
When its connection remains clear on the main path, a page can place
the separately rendered preparation recipes in a closed disclosure
using `protocol_graph_panels(..., collapse_precursors=True)`. Keep
assay-critical precursor chemistry visible when it supplies sequences
or a reaction needed to understand the main path. Keep published
source discrepancies visible and scoped to their preparation.

Refresh the inventory from the newly assembled site before selecting
the next 20. Prioritize visible detached sections, long introductions
before the first sequence-bearing reaction, and acquisition summaries
whose claimed read structure still lacks evidence.

### Checkpoint 12920 review shared compact layouts and readout placement

Apply the first-view standard to the next ranked published routes.
Check the default readout against existing source-qualified graph
declarations. Keep the selected read, its biological meaning, and any source conflict
that affects the main route in the default view.

For a page using the shared compact renderer, `compact_first_view=True`
moves full oligo order tables and detached after-workflow detail views into
closed disclosures. Graph warnings and source discrepancy annotations stay
open. Use this only after checking that the visible molecular workflow
carries the sequence and relationships needed for the readout.

Record first-view improvements and remaining chemistry gaps in the ledgers.

### Checkpoint 12940 trace evidence-supported sequence through the visible workflow

Use the rendered inventory to reopen sparse published routes alongside
the first-view work. Pick a specific missing sequence or strand handoff.
Check its source and orientation, then follow the interval from the
earliest supported molecular state through copying, cleanup and
sequencing submission. One verified interval can appear at several
steps as the same material is carried forward.

Archive read-through and published trimming examples can support fixed
regions. Keep the observed interval separate from the inferred physical
placement and the complete ordered oligo. When source-linked chemistry
remains open, record the concrete missing document or analysis
dependency and retain the supported portion of the workflow.

### Restart first-reading sign-off from the scMNase-seq example

The earlier disclosure pass left scMNase-seq with twelve visible reaction
labels before the readout, even though its supplementary-section flags
were clear. The revised page leads with the paired-end readout and its
conditional final-library diagram. Its open molecular view begins at
recovered MNase-protected DNA. Digestion, handling, the full preparation
and additional diagrams are available in closed disclosures.
See the [restart pilot ledger](../catalogue/curation_rounds/2026-12-07-first-reading-restart.tsv).

Rebaseline the first-reading queue against the latest assembled site.
Include previously reviewed pages in this queue. Keep earlier chemical
findings and source records as inputs. Run
`python3 tools/audit_protocol_presentation.py --first-view --site _site --format tsv`
and put user-reported pages first. A blank readout depth requires manual
inspection of custom headings and construct-only routes.

In each batch of twenty, inspect the default page with disclosures closed.
Check that the readout is easy to reach, the meaningful molecular changes
explain it, and independent material or workflows are clearly separated.
Use the full graph's states in the visible view. Record the revised
first-view disposition per page, including the readout location and the
open workflow's starting material and retained endpoint. Check the
assembled HTML for build-injected sections. Run the existing graph,
sequence and pairing checks before publication.

On the closed page, answer two questions before approving the first view.
What does each reported read or index measure? What changes does the
retained material undergo to produce that readout? Read the captions as
part of this check. Move operator instructions and provenance that does
not affect either answer into the relevant disclosure. Recheck a page
when a reader flags it, including pages with a previous sign-off.

The scMNase-seq follow-up keeps the paired-end assignments and final
library at the top. The visible captions describe changes to the
recovered DNA through size selection. The inferred adapter and its
uncertainty stay by the diagram, with the supporting citation trail in
the adapter source disclosure.

Use scMNase-seq as the concrete review example. The open readout states
what both mates measure and how cell identity enters the library. It
labels the TruSeq library as a reference and keeps the unassigned study
adapter and run details visible. The open workflow traces recovered
MNase-protected DNA into indexed amplicons. Digestion and recovery, the
complete preparation, full oligo orders and additional diagrams stay in
closed disclosures. Review similarly any earlier chemistry sign-off
that lacks a rendered first-view review.

The refreshed assembled-site queue has 508 catalogue entries, of which
418 have a rendered first-reading record. Continue with the 90 remaining
entries in ranked order, with user-reported pages first. A completed
chemistry-only review does not count toward that coverage.

### Checkpoint 12960 pair first-view sign-off with sequence repairs

Start with published pages from the first-reading queue. For pages with
several readouts or a long reference view, a direct jump from the intro
can keep the preparation and distinct endpoints in their original order.
Keep experimental read assignments visible and put conditional order
tables and detached compatibility diagrams behind disclosures. Carry
in-progress sequence repairs into this batch only after checking their
built first views against the restarted rules.

### Checkpoint 12980 check readout structure during first-view review

The site adds a generic readout when a custom builder omits structured
read content. Check each rendered page against that build behavior.
Keep a source-qualified read table in the render even if the opening
readout uses a shorter diagram or summary. For directly linked readouts,
check that the link precedes the workflow and reaches a unique visible
destination. Preserve separate acquisition sections when a preparation
has distinct modalities.

### Checkpoint 13000 look for sequence evidence while reviewing the readout

When a workflow shows one read-facing interval and leaves its mate empty,
check whether the same original explicitly specifies both. Nm-seq's
published trimming method distinguishes the two read orientations.
Show them as separate regional evidence unless a source establishes
their physical register. Apply the same check to already documented
adapter and primer contacts while continuing the ranked first-reading
queue. Prioritize user-reported pages and gaps whose original methods
are already available.

### Checkpoint 13020 trace recovered material into the readout

When opening the readout before the workflow, compare the named DNA or RNA
region with the retained material in the preceding step. The fastGRO
reference now carries the same local cDNA joins through PCR and library
recovery. Reuse those graph states where the source supports inheritance.
Prioritize remaining reports with missing primer or adapter sequence
alongside the next ranked first-view pages. Keep the cited-methods review
ahead of any raw-read analysis.

### Checkpoint 13040 check strand direction and cycle provenance

The redBS comparator now follows its retained junction bases into the
copy without assigning full oligos. Apply that check at strand changes
such as transcription, reverse transcription and copying. Keep the
known interval, its polarity and the corresponding precursor visible.
Give acquisition settings, recommended settings and post-processing
positions separate qualifications in the readout. Continue with reported
examples and the next ranked first-view pages.

### Checkpoint 13060 keep qualified contacts on the production route

The CEL-Seq review kept the retained DNA duplex paired while visually
separating the released RNA. DMS-seq now carries the compatible
linker-contact interval through circularization. In the next batch
check each newly placed adapter or primer interval against the retained
precursor. Preserve source-specific read limits where the compatible
diagram is stronger than the evidence for the actual run. Continue the
ranked first-view queue alongside reported gaps.

### Checkpoint 13080 keep modality-specific readouts distinct

The SNARE and OAK reviews show that a slot called an index can report
genomic sequence or aliquot identity depending on the library. State
what the slot measures in each selected modality. Keep cell barcodes,
sample indexes, UMIs and technical cycles separate. Link to each readout
when one page has several production libraries. Refresh the ranked
first-view inventory and record specific source blockers in the audit ledger.

### Checkpoint 13100 reuse library regions in the modality readouts

The G&T-seq review exposed a role-only endpoint that omitted the mosaic-end
interval already retained on both branches. Compare each final-library
panel and sequencing plan with the terminal graph state. Preserve shared
fixed regions, and keep source-specific acquisition claims independent
for each library. Continue from the refreshed first-view queue, excluding
pages already recorded in the restart ledgers and retaining open chemistry
questions in their source reviews.

### Checkpoint 13120 compare the retained copy and the final library drawing

The hydro-tRNAseq and TAPS reviews expose the difference between sequence
on a checked conditional copy and unsupported native primer assignment.
Use that copy for the library display where possible. When a separate
display is needed for labels or feature spans, validate that its fixed
bases agree with the represented copy. Keep exact acquired read roles
open whenever the original source only supports a compatible scaffold.

### Checkpoint 13140 review workflow length after moving the readout

The last pass put the readout within immediate reach, but some defaults
still show more than twenty reaction labels. Inspect the complete closed
view after adding an early readout. Where the graph already has a suitable
named intermediate, start the default workflow there and fold preceding
bench handling. Preserve visible changes that explain the library, keep
the graph and reaction states shared, and check that the shorter view
retains a visible sequence-bearing reaction. Record any route that still
needs a dedicated workflow edit.

### Checkpoint 13160 explain features already present at the starting state

When the named starting material already carries an identifier, a ligated
end or a selected fragment, indicate in the first view where that feature
came from. Check that the closed preparation actually depicts the cited
transition. Keep the final structure and readout easy to reach, and review
source-backed sequence or endpoint gaps discovered at either boundary.
Compare each distinct modality separately before signing off a shared view.

### Checkpoint 13180 put consequential uncertainty beside its readout

The original ASTAR-seq and HiRES views show why the reader should see the
library-specific evidence limits alongside read roles. Keep documented
source disagreements visible. Place nonessential version history and
conditions in the full preparation or notes. Verify that every prominent
sequencing link reaches the relevant display before primer inventories or
procedural appendices, and use the graph-retained sequence where it can be
shown without filling in unknown ends.

### Checkpoint 13200 end the first view at the last explanatory change

The scRibo-seq view ends at footprint-library size selection. Elution and
precipitation recover the same represented sequence and stay in the full
preparation. Consider the same endpoint choice for repeated terminal
handling and analytical aliquots. Verify continuity to the sequenced
material before shortening the view. Keep the cleanup or selection steps
that explain which represented lineage actually feeds the readout.

### Checkpoint 13220 resolve composite finishing steps against their sources

The spinDrop page had an unmodeled finishing edge even though its cited
inDrop guide described separate PCR and recovery. Prioritize remaining
unmodeled transitions and unavailable geometries in the published
first-view queue. When the evidence establishes the constituent operations,
represent them with their own graph inputs and outputs. Keep inherited
reaction order, primer identity and product geometry qualified separately.
Retain an explicit limit when the source supports only part of the path.

### Checkpoint 13240 check that each read enters the intended strand

The BLESS readout initially showed the distal tag in its read direction on
the top strand, even though the second read enters from the opposite strand.
Compare known read-start bases with the retained material and computed
primer positions, especially for asymmetric ends and opposite-facing tags.
Keep verified cores visible through boundaries with unknown outer arms.
For long-read libraries, show the physical topology and explain the
polymerase path without turning a traversal into a second molecule.

### Checkpoint 13260 connect identifier bases to the reported output

The CODEC correction shows that a published barcode length and a matching
primer site do not by themselves establish the raw read prefix. Where the
source specifies the prefix, compare its full local sequence in reading
orientation, including adjoining fixed bases. Distinguish the physical
identifier from the bases consumed or extracted during processing. When
only the local geometry is known, retain that checked interval beside the
reported output and leave the rest of the run layout unassigned.

### Checkpoint 13280 distinguish recommended settings from observed runs

The 10x 5′ v1 figure establishes where its recommended Read 1 stops.
The same construct contains fixed bases beyond that boundary. Keep
recommended and minimum cycles qualified, and report acquired roles
only where the run source establishes them. For processed reads that
exclude technical bases, record the raw layout and the processing boundary
separately. Continue checking source-supported local contacts before
expanding an inferred library drawing.

### Checkpoint 13300 trace the sequenced material through final handling

The molecular pixelation graph carries the retained library through QC
and represents PhiX as an independent molecule at loading. Use the same
trace in this batch: identify the selected library, follow it through
cleanup and any aliquot split, and check that the readout uses the
resulting state. Fold unchanged handling in the first view and give
independent controls and production routes their own labelled views.
If primer contact is conditional, qualify it on the displayed library.

### Checkpoint 13320 distinguish acquired output from analysis and references

For sequencing-based detection assays, identify the measured signal and
any processing that turns it into a result. Put the source-supported read
roles in the first view and link them to the retained library. Keep an
instrument recipe separate from a processed interval or a conditional
primer diagram. If the source reports different libraries or run settings,
identify which one the open workflow traces, and fold independent
preparations separately. For non-sequencing assays, give the instrument
or imaging endpoint its own readout without implying sequencing.

### Checkpoint 13340 give alternate preparations their own readout scope

Use the reported readout to identify the preparation the page follows.
When a source contrasts a control, optional branch, or later kit revision,
state the distinction near the affected result. Give each independent
preparation its own labelled disclosure and keep its primer contacts and
run settings scoped to that route. For vendor workflows, identify the
point where the guide ends and platform loading or acquisition begins.

### Checkpoint 13360 verify endpoints and revisit disabled source blockers

Continue first-reading review for native reporter, immune repertoire,
community profiling and optical assays. Put the measured signal and its
source scope ahead of the selected preparation. Fold detailed oligo and
handling references and retain distinct physical branches. Recheck a
bounded set of disabled records against the actual originals or verified
access failures and record the precise missing evidence. Count a repaired
protocol in public first-reading coverage only after it passes the
publication gate and its rendered default view has been checked.

### Checkpoint 13380 test narrow blockers against their exact originals

Refresh the findings for selected disabled protocols. Start from routes
with visible sequence and a named remaining source obligation. Check the
specific article, supplement, kit revision or deposited run that could
resolve that obligation. Preserve supported regional contacts and recoveries
even when the full assembly remains open. Record the resulting graph and
preview checks per protocol. Restore a page only once the remaining source
obligations and normal publication gates pass and its first-reading view
is ready.

### Checkpoint 13400 distinguish source coverage from exact sample assignment

Use current graph and preview findings to identify a specific missing local
transition, source revision or readout. QuantM shows that a documented
discrepancy can be represented from its explicit original order while
the actual stock and acquisition remain qualified. Where a genuinely
required original or native input is still unresolved, preserve the
hold. Use a traceable regional or conditional contact wherever evidence
supports it, and verify any restoration against both catalogue and site
eligibility.

The [checkpoint ledger](../catalogue/curation_rounds/2026-12-08-disabled-source-13400.tsv)
records twenty rebuilt private previews. All lead with sequencing and
retain one specific source obligation. ac4C-seq and m1A-ID-seq also lack
visible production sequence once their analytical controls are folded.
Keep the twenty disabled and return to the ranked public first-view queue
while the recorded source dependencies are pursued in later rounds.

### Checkpoint 13420 check the assembled output type

The site was adding a generic sequencing section to all 33 constructed-DNA
pages. Preserve the explicit construct endpoint through assembly and keep
the fallback for sequencing pages whose builders omit a read layout.
Inspect the rendered output type during first-view review. Record any
unmodelled recovery separately from whether the visible page explains its
declared endpoint. For NGS pages, verify either an early readout or a direct
link to each visible modality before the open molecular workflow.

The [checkpoint ledger](../catalogue/curation_rounds/2026-12-08-first-reading-13420.tsv)
covers 13 sequencing pages and seven construct examples. Spear-ATAC,
INSIGHT and LIBRA-seq remain outside this checkpoint's native-analysis
review and are not counted in first-view coverage.

### Checkpoint 13440 compare historical run records with chemical scope

Recheck private previews that already show fixed production bases. Pair
each archive record with the defining preparation before assigning its
readout. Keep instrument cycles, deposited spot length and downstream
alignment length distinct. Treat published but inaccessible chemistry
tables as open source items. A matched run can support its read layout
while adapter occupancy and earlier molecular handoffs still need
independent evidence.

The [checkpoint ledger](../catalogue/curation_rounds/2026-12-08-disabled-source-13440.tsv)
records nineteen rebuilt previews and the deferred CapZyme scope. CapSeq's
reverse adapter exposed a verifier false positive. The linter now reads
the Scene's explicit sequence bounds, so an amino-modification label
beside a longer partner cannot be parsed as sequence. The declared stem
contact is still checked.

### Checkpoint 13460 distinguish analysis filters from acquisition

When the paper and its deposited analysis script describe different
read or flag assignments, record the exact locations and preserve the
discrepancy next to the readout. Assign acquired roles from the acquisition
evidence. Qualify how each role is used for the selected analysis and
leave any effect of a differing filter unquantified unless assessed.
Review the 20 disabled entries against their specific source obligations.
The [construct follow-up](../catalogue/curation_rounds/2026-12-08-first-reading-13460.tsv)
removes the two sequencing tables supplied directly by construct-page
builders. All 33 construct outputs now pass the no-sequencing check using
the assembled pages and those two rebuilt endpoints.

### Checkpoint 13480 distinguish documented handoffs from opaque preparation

Check source-inventory and graph-shape findings together with the named
source obligations. A documented sequencing submission can be represented
even when the preceding assembly remains unresolved. Keep its missing
reagents and product geometry open and avoid fabricating an unspecified
stock to stand in for the preparation. Use explicit operation types for
reported chemistry supported by the original.

Compare dated analysis code with the published readout where the original
repository is linked. A revision available when reads were deposited
can establish an early implementation of a filter. The exact executed
revision still requires a sample-specific record.

The [checkpoint ledger](../catalogue/curation_rounds/2026-12-08-disabled-source-13480.tsv)
records twenty rebuilt previews. There are no publication restorations
in this round. The bulk NOMe-seq CI failure was a stale computed fact in
the research note. Rebuild the notes of touched protocols when editing
model constants or rendered read assignments.

### Checkpoint 13500 separate inventory coverage from unresolved molecular geometry

For private graphs with many findings, group the fixes by the exact paper
or vendor sections that establish each reaction. Clear inventory findings
for source-backed operations and named stock roles. Preserve independent
holds for unknown kit editions, occupied contacts and unexplained assembly.
At a pooled or split transition, show only the supported relations and
keep each molecular population visually distinct. A related archive pair
supports a readout only within its verified sample and preparation scope.

The [checkpoint ledger](../catalogue/curation_rounds/2026-12-08-disabled-source-13500.tsv)
records twenty verified private previews. Each still has a source or
graph hold for publication.

### Resume the first-reading audit from the assembled catalogue

The deployed scMNase-seq page confirms the first-reading restart. The
paired-end readout comes before the five open reactions. The revised
walkthrough extends through the reported size selection so it reaches the
library in the readout. Digestion and recovery, extra molecular diagrams,
bench conditions and other outcomes remain folded. The adapter reference
and its source limits belong beside the affected drawing. See the
[rendered comparison](../catalogue/curation_rounds/2026-12-08-first-reading-scmnase-seq.tsv).

Of 508 public entries, 440 have a rendered first-reading record. Review
the remaining 68 in batches of twenty, putting user reports first. Reopen
a prior record when the assembled first view has materially changed or
it fails the updated criteria. Keep chemistry and source work in the
same audit, but track it separately from first-reading sign-off.

Use the ranking to select pages, then read the assembled page with all
disclosures closed. Verify the visible read assignments, follow the
retained molecule from its starting material to the displayed endpoint,
and record which supplementary sections were folded. Each open reaction
must explain a molecular change, a required contact, or a selection that
affects the endpoint. A construct-only page explains its constructed
product. Check any site-added sections and keep consequential source
limits beside the affected readout or diagram.

### Checkpoint 13520 lead with the actual construct endpoint

For construct-only pages, name and qualify the retained product before
the graph. Fold reagent orders, independent assembly routes, and detached
reference views. When a local view carries the demonstrated sequence for
a production contact or selection, keep that view visible and name its
role. Do not assign new product sequence to make a symbolic endpoint pass
the sequence gate. Distinguish a reported downstream measurement from the
declared construct endpoint, as on Splinkerette PCR.

Use the [checkpoint ledger](../catalogue/curation_rounds/2026-12-08-first-reading-13520.tsv)
for the twenty audited pages. This brings recorded first-reading coverage
to 460 of the 508 public entries, with 48 left in this baseline. Keep the
first-reading queue distinct from source repair and recheck changed pages
after site assembly.

### Checkpoint 13540 pair first-view review with native archive verification

When an archive reports paired spots, keep the aggregate spot length
separate from individual mate lengths and programmed cycles. Confirm
the exact sample and accession before taking readout evidence from the
archive. Check the original methods for which library was run on each
instrument, as in RAP-DNA and its separate RNA analysis.

Use the [public ledger](../catalogue/curation_rounds/2026-12-08-first-reading-13540.tsv)
for eight first-reading updates. This brings recorded coverage to 468 of
508 public entries. Keep the [private source ledger](../catalogue/curation_rounds/2026-12-08-disabled-source-13540.tsv)
under its own publication gates. Fixed bases in a comparator or independent
probe preparation do not establish sequence on the retained library route.

### Checkpoint 13560 match acquisition to the selected preparation

Match a deposited run to the specimen, experimental branch and library
before assigning acquisition details. Verifying one run can establish
platform and layout while leaving cycle count, index placement and
other study libraries open. Keep discrepancies at the readout when the
published recipe and archive report different quantities or lengths.
For methods that sequence both a biological library and a separate
lookup library, show the two readouts and label their molecular routes.

Record source-backed inventory assignments without collapsing coupled
stock components into a single unspecified reagent. The
[checkpoint ledger](../catalogue/curation_rounds/2026-12-08-disabled-source-13560.tsv)
tracks the known molecular handoffs and remaining publication gates
for twenty private previews.

### Checkpoint 13580 reconcile conflicting archive identifiers

When an archive title conflicts with more specific submitter fields,
check the original sample record and the matching run. Record which
fields establish identity and keep the discrepancy next to the readout.
Use explicit experiment aliases to distinguish closely related samples
such as nuclei and spheroplast libraries. Keep a project-level accession
distinct from independently listed author data, and assign computational
references only to the organism and preparation they describe.

The [checkpoint ledger](../catalogue/curation_rounds/2026-12-08-disabled-source-13580.tsv)
records verified readouts and the remaining native geometry and source
holds across twenty private previews.

Prioritize the remaining single source holds in sequence-bearing
CLAPS-seq and RELACS previews in the next restoration pass. Use the
named source obligations rather than rerunning the broad readout pass.
G4access also has a specific remaining source hold and still needs a
visible production sequence.

### Checkpoint 13600 verify the exact remaining publication holds

Run `tools/protocol.py audit <protocol-dir>` on changed wrapper-free
previews. It reports graph findings, visible sequence and pairing on an
in-memory render. Compare the exact graph findings with the recorded
obligations. A native self-test that expects an incomplete preview can
pass even when a new graph error has appeared. For example, CATS had a
descriptive Read 1 use where exact primer plans require a controlled
handling key. The selected RNA-control test now pins the one remaining
run cycle-allocation hold.

When a rendered original establishes a specific retained class, model
that class and leave the finer limits explicit. CATS Supplementary
Figure S5A establishes the C39R band relative to a marker and shows the
post-extraction profile. It leaves the precise excision boundaries open.

The [restoration ledger](../catalogue/curation_rounds/2026-12-08-disabled-source-13600.tsv)
records ten reviewed candidates. Continue from their exact source and
coverage holds when the relevant originals or sample evidence become available.

### Checkpoint 13620 distinguish physical acquisition from processed read labels

For archive-supported preparations, separate instrument mates, processing
labels and molecular orientation. In adductSeq the parser detects a linker
and reassigns mate labels for analysis. The deposited run establishes the
paired layout and mean spot length. The sample extraction record also
supports a typed handoff from recovered DNA through sizing, selection,
end repair, adapter ligation and PCR. Preserve the remaining uncertainty
about the ordered stocks and their native contacts.

The [source ledger](../catalogue/curation_rounds/2026-12-08-disabled-source-13620.tsv)
adds ten candidates to checkpoint 13600 for the twenty-protocol push.

### Checkpoint 13640 follow the named source hold and qualify inferred readouts

The [source and molecular ledger](../catalogue/curation_rounds/2026-12-08-disabled-source-13640.tsv)
tracks ten native methods. Separate study-specified fixed intervals
from compatible kit-family intervals and individual stock orders.
For example, the G4access ligation drawing now establishes both
conditional junctions before they appear in the PCR copy. The HAC
reference carries the same primer and copied adapter through RT,
with an unassigned index in the conditional PCR product.

For multi-preparation methods, confirm that the graph entry point and
the renderer select the same sample and endpoint. SMAC-seq had returned
the yeast graph while showing the human schematic. Verify what the
study or deposit can independently resolve. The CATS read-position
plot supplies a lower bound for the control pool, while the reported
run total leaves the mate and index schedule open.

Restore the selected 3P-seq L2 route after checking the delegated
adapter-activation source, the carried cDNA and primer register, and
the matched original deposit. Its bounded read subset supports the
inferred read start. QTI-seq captures the selected loaded duplex and
verifies its custom primer contact. Its deposited reads leave the
study barcode assignment and handling of the inferred prefix open.
Both methods keep unassigned native primer occupancies and original
cycle schedules visible. The [first-reading record](../catalogue/curation_rounds/2026-12-08-first-reading-13640.tsv)
brings the restarted review to 470 of 510 public entries.

The next restoration queue includes 2b-RAD's represented platform
preparation and run assignment, the defining Methods and RT delegation
for 3′READS, and the BL-Hi-C fixation and library evidence. The previews
already contain qualifying sequence. Start with their named holds and
confirm that the chosen preparation is the one shown and sequenced.

### Checkpoint 13660 separate historical reference chemistry from the selected study

The [source and molecular ledger](../catalogue/curation_rounds/2026-12-08-disabled-source-13660.tsv)
records ten updated previews. Bentley’s recovered Experimental Methods
show that the historical single-read and paired-read surfaces differ.
Use its PE1-compatible route to explain the GBS retained strand while
keeping Elshire’s own single-read layout and unverified flow-cell
implementation explicit. A directly delegated instrument manual is a
separate original to resolve. For D-seq, preserve the carried cDNA
stop boundary and keep the later authored linker order in a labelled
comparison. The original processed tracks leave the acquisition layout
open.

Use the exact deposited sample to qualify a study-wide platform
statement. The selected Ribo-ITP K562 replicate supplies a HiSeq 2500
assignment, UDI class, and physical selection bounds. It leaves the
historical oligos and acquisition mask open. In AHARIBO, the matched
RNA-seq experiment and processed-BAM deposit establish a different
readout from the footprint series.

Continue from the named original and molecular holds. In particular,
include RAP-RNA’s original Extended Experimental Procedures and the
direct probe-order workbook in the next source review before considering
a read subset. The completed checkpoint and 13640 give twenty protocols
for this push.

### Checkpoint 13680 retain the selected route from source to readout

The [source and molecular ledger](../catalogue/curation_rounds/2026-12-08-source-13680.tsv)
records ten updated protocols. RAP-RNA’s final U1 AMT procedures,
ordered U1 probes and original 2013 library delegate now support a
continuous selected route. Both primer sites are computed on the
inferred library. The matched archive subset supports the deposited mate
lengths while leaving original cycles and physical occupancy open.

Compare recovered versions of record against any manuscript-derived
windows before reusing prior graph parameters. For DMS-seq, the final
Methods and Figure 1a agree on narrower RNA and cDNA selection windows
than the associated manuscript. Preserve that discrepancy beside the
workflow. Choose the graph entry point and the default reading view from
the same archive-matched route. The original 3′READS CU₅T₄₅ deposit
identifies forward sequencing and leaves the separately described
reverse workflow as a comparison.

The [first-reading record](../catalogue/curation_rounds/2026-12-08-first-reading-13680.tsv)
records restored RAP-RNA and the recheck of DMS-seq. First-reading
coverage is 471 of 511. Continue with the remaining native-source
holds, including primary run identity or oligo provenance where the
current publication checks depend on them.

### Checkpoint 13700 keep sample differences beside the affected drawing

For scMNase-seq, the published Supplementary Methods cite Barski and
select 160–300 bp library fragments. The GB3722 sample record cites Jin,
reports circular carrier DNA during recovery and selects 200–300 bp.
Keep the published route as the default. Keep the sample-specific
differences next to it and make both inferred adapter strands accessible
in one disclosure. Confirm that the default readout explains what the
mate pair measures and the workflow reaches the selected library.

Use the [checkpoint ledger](../catalogue/curation_rounds/2026-12-08-source-13700.tsv)
to resume source holds at the named original or unresolved molecular
relation. Keep archive identity and read layout scoped to the matched
sample. For GB3722, review the referenced kit guide before sampling the
linked run for junction evidence.

Nine revised previews remain disabled. Continue from their named holds.
Check prominent readout gaps before spending a round on the exact order of
preparative steps already folded away. Keep the 471 public first-reading
records and restart an individual review when its default view changes.

### Checkpoint 13720 compare the ordered primer with the completed arm

The scMNase-seq source chain leads to Illumina’s historical Multiplexing
guide. The guide and oligo table distinguish two InPE primers from the
separate index primer. Keep the primer inventory in the folded kit
comparison. Use the matched GB3722 reads to qualify both sequenced
adapter arms and describe the observed mate lengths in the readout.
Keep the physical study stocks and original cycle schedule open.

Use the [source ledger](../catalogue/curation_rounds/2026-12-08-source-13720.tsv)
to pick the next named holds. Confirm the selected route from the
publication, the delegated library interface and the archive record. If a
read-through match supports an interval, record its mate, exact span and
how it recurs across the bounded subset.

Recheck the original scDNase-seq PCR inventory against Jin’s delegation
and any local exceptions. The Illumina guide supplies a third stock for
the kit comparison. Confirm which stock roles belong to the study’s
selected library before changing the graph.

### Checkpoint 13740 distinguish vendor-compatible contacts and study acquisition

The scDNase-seq kit comparison verifies distinct InPE 1.0 and InPE 2.0
contacts that overlap on a ligated reference strand. Show each separately
and keep the modified study PCR mixture open. The selected mouse ES cell
archive supplies a single-end layout and platform. Keep that readout
beside the general Methods platform and keep the original cycles open.
Show the recovered DNA and retained library route before the full
preparation and companion views.

Continue from the named original or unresolved molecular relation in the
[source and molecular ledger](../catalogue/curation_rounds/2026-12-08-source-13740.tsv).
For archived barcode assignments, verify sample identity and the precise
author file revision before accepting the design, lane key or a copied
barcode feature. Keep the published and archive records visible when
they disagree on a consequential sequence or acquisition detail.

### Checkpoint 13760 retain the molecule that explains the readout

Circulome-seq’s readout depends on the same nine target bases appearing at
both ends of a library from one insertion. Draw each covalently tagged
strand before fill-in, then carry both copies into the indexed molecule.
Check that the two reference primers start in those copies. Keep the
original circle size and sequence open. The WTexo ENCODE files establish
the paired deposited layout for the exonuclease-treated class. Their
metadata leave the exact tagmentation branch and run cycles open.

Continue from the [source ledger](../catalogue/curation_rounds/2026-12-08-source-13760.tsv).
Review the recovered Caruccio chapter's applicability to the historical
Nextera XT route before drawing further conclusions from the archive.
Treat the ExoV-to-library transfer and the historical kit stocks as
separate source questions. A comparator can support a local contact
while the study's ordered stocks remain unassigned.

### Checkpoint 13780 verify whether archived lengths describe the deposited reads

The recovered Caruccio chapter provides a general Nextera precedent. Its
GAII column recovery and four-primer PCR belong to that kit generation.
Keep the historical XT neutralization comparison folded and retain the
other tagmentation outcomes separately from the native circle shown.
The matched WTexo FASTQ prefix has variable lengths despite the archive's
76-base file label. Record the observed range and scope next to the read
assignments. A bounded motif search can leave the study stock open.

Use the [source ledger](../catalogue/curation_rounds/2026-12-08-source-13780.tsv)
to continue from the named original or unresolved transition. Check
author-supplied processing scripts when prose and oligo tables disagree.
Keep processing offsets, physical oligo lengths and archive lengths
distinct in the molecular model and readout.

### Checkpoint 13800 renew first-reading sign-off on the assembled page

Use scMNase-seq as the reference for a first reading. Explain the mate
pair and cell index beside the inferred final library. Follow the
recovered protected DNA through end preparation, ligation, indexing
and selection. Put digestion and handling in the full preparation
disclosure, and give individual reference diagrams their own labels.
Keep the difference between published and sample-specific preparations
beside the route. Apply this placement to other early readouts, including
RamDA-seq's deposited read lengths and its separate primer-pool evidence.

Restart first-reading sign-off against these rules. Carry forward
chemistry and source findings. Open the assembled public pages in
ranked batches and check them with all disclosures closed. Start with
user-reported pages, open supplementary material and delayed readouts.
Verify a top-of-page link when the readout follows the workflow. Open
each independent disclosure to check what its label promises, then close
it for sign-off. Record what the reads measure, the retained starting
material and endpoint, and the source limits needed to interpret the route.

The assembled baseline has 511 built schematics. The tool found one
page with open secondary material and 254 with visible reactions before
a recognized readout. Those counts rank inspection. A later heading may
have a top-of-page link, and a construct may have no sequencing readout.
Apply the current sign-off to each public page. Use it for disabled
previews when they approach restoration. Keep the standing source and
molecular checks for publication.

### Checkpoint 13820 distinguish early navigation from late readouts

The original sort could not distinguish a delayed heading from a
delayed readout that already had an early shortcut. The assembled
baseline has 254 pages with a recognized readout after visible
reactions. Of these, 190 have an early link to a unique, visible
readout destination. Prioritize pages with open secondary material
and the 64 later readouts without a recognized shortcut. Check the
destination directly for custom headings. An early link addresses
navigation. It still leaves the readout and molecular route to review.

When revising a linked readout, put the assignments at the top if they
explain where to begin reading the chemistry. When a chronological
span includes a series of washes or measurements, use the same graph
states before and after the handling and keep the full sequence of
operations in a disclosure. Where a preparation yields distinct
libraries, identify what each library measures and keep its workflow
separate. Carry forward each sample, reference and geometry limit.
Keep the structured read tables when replacing a shared page layout.
Check the assembled page for a generated generic row, which can hide
the loss of those tables behind a still-present “Sequencing readout”
heading.

The [first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-13820.tsv)
records nine public pages reviewed and revised in this round.

### Checkpoint 13840 inspect the retained sequence before approving the layout

Continue the ranked queue alongside the previously reported Chem-seq,
MARIO and scMethyl-HiC pages. Check inferred base tracts where a
readout depends on them. A panel can pass pairing lint with a known
paired region still represented as an unpaired placeholder. Compare
the graph contact and copy with the source-owned strand. Keep any
unknown insert lengths, template occupancy or stock identity scoped
to the relevant diagram.

For the Chem-seq reference, check the candidate adapter's contact at
both ends of the retained fragment. The default route begins with
purified captured DNA and ends at the selected library band. Keep
the alternate capture preparation and the full source conditions
available in their own disclosures or research notes. The recovered
Marson supplement gives the historical library preparation directly.
Carry the unresolved published Chem-seq Methods into the next source
pass before attempting read analysis.

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-13840.tsv)
records the ten inspected pages and their remaining source limits.

### Checkpoint 13860 match both libraries to the same published sample

Use the reported read file contents where instrument cycle counts and
loaded primers remain open. For paired modalities, verify the sample,
panel, material and read roles independently for each library. The
CITE-seq GEO family file identifies two 13-antibody CBMC records and
a separate PBMC validation experiment. The authors' later diagram
corroborates the ADT read direction with a different tag width and an
additive primer. Keep the 2017 panel orders and local scope in the
production graph.

Continue ranking public readouts that follow long workflows. Keep
source disagreement next to the read it affects. Open the graph's
shared preparation through molecular separation and show the retained
branches with a meaningful endpoint. Fold the bench procedure and QC.
The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-13860.tsv)
records the ten pages and their remaining limits.

### Checkpoint 13880 review long routes after the readout

Prioritize pages that still expose long bench or QC routes after an
early readout. Open a retained reaction only when it explains a
molecular change relevant to the readout. For QuRIE-seq, show where
the shared bead-primer supply copies mRNA and tagged antibodies, then
identify how library selection and finishing differ by branch. Keep
the original reporter procedure and full graph available in disclosures.

Check published read assignments against the matched sample metadata.
QuRIE-seq GEO describes separate biological and identifier reads for
both libraries. Preserve the distinction between the reported archive
read length, the processed tag and the original cycle mask. Where a
printed oligo supports a local extension, verify the sequence
continuity and label the unobserved precursor as conditional.

The [first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-13880.tsv)
records the ten pages and their remaining limits.

### Checkpoint 13900 show which coordinates the source actually defines

Keep a distinction between the physical library, the acquired read and
a trimmed interval used by software. Match an author analysis file to
the published release and verify both its configuration and how the
implementation uses it. DAb-seq's final release assigns split UMI and
antibody positions only after removing the tag handles. Its example
quality threshold differs from the published Methods. Keep the
acquisition and study-specific analysis settings scoped accordingly.

For joint profiling, trace one selected molecular route and explain
where the other retained library diverges. Fold the technical tube
replicates, QC and separate sequencing contributions. Keep the
representative final interval and selected sample or assay in view.
The [first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-13900.tsv)
records the ten pages and their remaining source limits.

### Checkpoint 13920 show which retained ends meet

When a circle or concatemer explains the readout, keep it in the first
view. Show the terminal contacts on the retained precursor when the
sequence supports them, and state the scope of any inferred alignment.
For scRICA-seq the printed linker checks against both cDNA ends. The
assembly intermediates and complete Tn5 ends remain open. The
representative TSS path explains the Read 2 tags and identifiers, with
the TES endpoint and paired accessibility boundary visible beside the
readout.

When the same paper runs independent preparations or instruments, name
each readout with its own source scope. A compatible endpoint diagram
can sit beside the study readout if the caption identifies whose
structure it represents. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-13920.tsv)
records the checks across ten pages.

### Checkpoint 13940 separate sequential readouts and physical handoffs

Put each acquisition purpose beside its measured features. For
Seq-Scope the coordinate read supplies an HDMI whitelist and leaves
the flow cell for conversion into the capture array. The expression
reads use that whitelist and acquire the UMI and transcript. Show the
checked Read1-DraI contact and the retained fragment after cleavage
before following capture and RNA library construction.

Where a method finishes on a different sequencing platform, state the
assay's actual read layout and label the linear precursor or
compatibility drawing near the diagram. Keep the platform handoff
visible when it changes the retained molecule. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-13940.tsv)
records the ten pages and their remaining boundaries.

### Checkpoint 13960 show the probe or primer evidence behind the read

When a named historical kit and its archived guide agree on stock
roles, use the matching vendor sequence as an explicit inference if
the studied edition is still open. Follow the inferred segment
through the retained product and show the checked contact. For
original CEL-Seq, the RA3–RTP contact supplies the cDNA while the
adapter modifications and historical indexed PCR order remain open.

Distinguish a reported lesion or contact coordinate from the base the
instrument directly acquires. Give each mate or index its role in
the method, and show samples, variants and platform comparators under
their own labels. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-13960.tsv)
records the evidence and verification for ten pages.

### Checkpoint 13980 match archived mate lengths to the selected run

Use the read starts and spot length in archive metadata when they
give both mate boundaries. Scope the result to the deposited run.
Where the archive's experiment record and the article describe
different preparations, document the differences and give each
record its own scope. RIC-seq now connects the selected RNA join to
the junction copied in cDNA and shows the separate labelled singleton
class through affinity selection.

For joint profiles and separate controls, keep each readout beside
the molecular route that explains it. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-13980.tsv)
records the checks across ten pages.

### Checkpoint 14000 retain the shared identity through separate libraries

Place each modality's endpoint beside its actual read assignments.
Show the handoff that gives each library its shared identifier,
including an index read that measures a cell barcode. When vendor
originals establish the same primer part number, test the supported
local contact on the retained precursor and label the inference.
TEA-seq's Primer B contact leaves the distal ATAC contact open.

Apply the same distinction when an optical decode or computational
segmentation provides the identifier. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14000.tsv)
records the checks across ten pages.

### Checkpoint 14020 check the PCR amplicon against the physical primer species

When one primer binds both inward-facing template sites, verify its
contribution at both amplicon ends using the single declared reagent.
Derive the copied interval from the binding coordinates. Drop-seq
now excludes the bead linker from WTA and carries the amplified
bead-derived region through the representative tagmentation class.

Keep the reported replicate assignments visible when the same bead
variant occurs at different read lengths. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14020.tsv)
records the verified changes across the batch.

### Checkpoint 14040 carry bead junctions into the selected library

Use the recovered physical capture primer in the RNA-to-cDNA path.
Carry unresolved joins forward with the fixed bead-derived features
and check the product between the two primer sites. PIP-seq now
preserves the unresolved barcode and capture-tail junction in the
copied precursor. Its compatible sequencing reference keeps its
separate scope.

Read lengths in a supplementary data table belong to the named
libraries. Keep later kit and processing variants separate from the
prototype. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14040.tsv)
records the ten pages and their remaining boundaries.

### Checkpoint 14060 preserve tagged strand identity across recovery

Follow both strands of the selected duplex through tagmentation,
crosslink reversal and physical transfer. Preserve its paired
interior when the native transferred ends and fill tract remain
unassigned. ChIPmentation now shows the retained H3K4me1 route next
to the selected single-read deposit, with the conditional ATAC
primer reference available separately.

Keep run-specific read lengths distinct from instrument setup and
from separate library entries. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14060.tsv)
records the ten pages and their remaining boundaries.

### Checkpoint 14080 keep a partition barcode attached to independent molecules

Show the genomic duplexes in a partition separately from the copies
they produce. Follow the barcode, random-primer interval and selected
insert through end preparation and into the representative sequencing
structure. Keep the compatibility inference at the diagram.

For ChIA-Drop, identify the two archived mate spans from the documented
spot and start coordinates. Keep the instrument and length reported in
the published protocol beside the separate deposited run. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14080.tsv)
accounts for all ten pages and their remaining source limits.

### Checkpoint 14100 keep controls and platform recipes beside their own evidence

Select the next native routes from the assembled-page ranking. Include
pages with an early readout when independent workflows still dominate
their open view. Refer to a separate control briefly at the readout
when it uses a different acquisition recipe. Keep the read roles and
physical endpoints distinct when one published method uses several
platform recipes or outputs.

For ChAR-seq, follow the original bridge strand carrying the affinity
mark through on-bead adaptation. Show the inferred local hairpin bond
on the selected duplex and carry the retained insert into the
sequencing-compatibility view. The open route follows the fly
contact library and gives the paired RNase control its own label. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14100.tsv)
records the ten pages and their remaining evidence limits.

### Checkpoint 14120 trace readout through preparation and computation

Check selected directory IDs against the restarted ledgers before
assigning a protocol. The highest-ranked unreviewed pages include
workflows with an established early readout and excess open panels.

Show the physical molecule and the acquisition beside the analysis
that interprets it. PAIso-seq now follows the native RNA tail from
extension and RT through the cDNA duplex into the circular template.
It distinguishes polymerase acquisition, consensus generation and
downstream pass filtering. The checked RT contact uses the added DNA
and the 2019 printed primer. The displayed SMRTbell leaves historical
hairpin geometry and the sequencing primer site open.

Apply the same distinction to captured fragments in Smart-seq3 and
the comparative conversion libraries in redBS-seq. Give reads, controls
and analytical exclusions their actual source scope. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14120.tsv)
records the ten pages and their remaining evidence limits.

### Checkpoint 14140 preserve the primary duplex through independent controls

When a reaction carries sample, controls and carrier in one tube,
give each independent population its own group. Carry the internally
paired sample and control insert spans through end preparation and
use the graph's retained sample PCR product for the sequencing view.

For EM-seq v2 the index-well example now supplies a labelled local
sequence at PCR. Its placement in the native duplex and the selected
well remain open. The assembled first view shows the physical
conversion product, the meaning of the base calls and the vendor's
run-dependent acquisition examples. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14140.tsv)
records the ten pages and their remaining evidence limits.

### Checkpoint 14160 distinguish instrument cycles from the usable read span

Keep total acquisition, fixed adapter bases and usable biological
sequence in the readout when they differ. TAIL-seq now follows the
native RNA end through 3′ adapter capture and sequencing. The open
view shows one upstream digestion event and the indexed duplex.
Read 2 has 251 cycles, with up to 231 for the native RNA end after
the adapter prefix. The fluorescence tail estimate and the reported
short-tail analysis cutoff have separate labels.

Use the same distinction for run-specific trimming and orientation.
An instrument recommendation, an observed protocol variant and an
inferred compatibility diagram each need their own scope. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14160.tsv)
records the ten pages and their remaining evidence limits.

### Checkpoint 14180 revisit publisher supplements at source gates

A publisher attachment can resolve details left open by an author
manuscript. The recovered Micro-C supplement adds PNK, the three-base
inline adapter barcode, named PE primers and the PE-50 recipe. Keep
the observed read processing and the scoped vendor-derived primer
sequences separate. The native adapter contacts and barcode position
remain open.

Where an original gives a sample type, read configuration or barcoding
scope, put it beside the corresponding library. Preserve unresolved
index acquisition when a legacy generated table implied that the
index was absent. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14180.tsv)
records the ten pages and their remaining evidence limits.

### Checkpoint 14200 carry the sequenced interval from the production graph

When a readout uses inferred library geometry, build it from the
retained production state. ChRO-seq now draws the submitted Jurkat
Q5 duplex with the inherited VRA3 interval and read-supported VRA5
interval. The two recovered RNA regions retain their identity across
the adapter ligations. The sequence orders and occupied contacts of
the original RT and PCR primers remain unassigned.

Use distinct labels for archive spots and instrument cycles and show
which native endpoint the mapped read represents. Keep sequenced signal
separate from inferred structure and each optional library. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14200.tsv)
records the ten pages and their remaining evidence limits.

### Checkpoint 14220 verify read features on an explicitly scoped library

When source primers and the retained precursor establish a representative
library, derive the read positions from that library. Prox-seq now
checks all three plate primer contacts and follows the constrained UMI
and both protein barcodes into the reporter read. The i7 example and
unassigned physical i5 length have separate labels. Keep native index
and contact limits beside the model.

For each panel, match the acquisition to the actual experimental
branch. Preserve previously documented alternatives in their own
disclosures when the source reports a different native read layout.
The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14220.tsv)
records the ten pages and their remaining evidence limits.

### Checkpoint 14240 preserve the closure through a topology-changing preparation

Derive the captured interval from the same closed construct that supplies
the shearing substrate. The Nextera Mate Pair model now carries the
published reverse-complement ME followed by ME across the circle closure
into the recovered fragment and the TruSeq library. The depicted original
right and left genomic ends explain the outward alignment of the reads.
The actual kit run cycles and selected Set A member remain open.

Apply the same distinction between physical library and analysis to
barcode trimming, nanopore concatemers and RNA modification readouts.
Keep alternate insert classes and later protocol revisions separately
labelled. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14240.tsv)
records the ten pages and their remaining evidence limits.

### Checkpoint 14260 verify what each read measures against the actual preparation

In UMI-4C the Read 2 start is a genomic coordinate used for molecule
counting. The six-base adapter index is a separate physical feature
whose run acquisition remains open. Use the defining GEO sample to
support end preparation and strand release. Show the difference
between the order of the GEO description and the modeled order beside
the route, and distinguish the GEO sample viewpoint from the illustrated
primer pair.

Keep reporting and analysis limits next to the readout they affect.
Nm-seq exposes the original mRNA mispriming artifact and distinguishes
the corrected method. Multi-CUT&Tag distinguishes index assignments
for bulk and single-cell acquisition. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14260.tsv)
records ten more pages, bringing restarted sign-off to 230 of 511
public schematics.

### Checkpoint 14280 scope measured reads to the sequenced sample set

Put exact read lengths beside the experiment that reports them. The
Ovation eight-mouse comparison supplies paired 50-base reads. The
separate shearing comparison supplies the representative physical route
but leaves its own read lengths open. Retain the primer-derived RNA region
through second-strand copying. Show the paired cDNA there, and place the
bead handoff and cleanup in the full preparation. The compact rendering
checks that each omitted handling step preserves the drawn state.

Keep the experimental read signal visible with the molecule it describes.
PAR-CLIP shows the conversion signature, while PARIS and SPLASH show
joined RNA regions. The Chromium pages show where gene-expression and
antibody-derived readouts differ. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14280.tsv)
records sources, limitations and verification for this batch.

The HRF-seq source check found a native bacterial ribosome experiment
and a separate expressed RNase P experiment. This batch's eukaryotic
route review leaves the page awaiting its own first-reading sign-off.

### Checkpoint 14300 distinguish the molecular identifier from the location a read reports

The native HRF-seq ribosome route now leads with the seven-base
molecular barcode and the two mapped positions. Read 1 supplies the
reverse-transcription stop after the barcode. Read 2 supplies the
random priming position. Keep the physical sample index visible with
its acquisition unassigned. The open view ends at library size
selection and the full graph shows which materials were pooled.

Use the experiment that sequenced a native sample for its acquisition
settings. For scFIND-seq, the cited Clark study supplies the
astrocyte run and how the first mate was used. Keep the limits of the
later method diagrams beside their respective evidence. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14300.tsv)
records the ten pages and their remaining evidence limits.

### Checkpoint 14320 verify both arms of a reported splint

The stLFR ordered workbook reduces the bead-capture ambiguity to a
local, checkable nick. Derive both RNA bridge contacts from the actual
bead and transposon oligos and carry the same strands into the ligated
product. Keep genomic break and circle assembly limits with the
downstream route. The reported genomic mates precede that walkthrough.
The early barcode field shows the three codes and two linkers and
distinguishes file conventions from instrument cycles.

Apply the same scope checks to a vendor-recommended read length,
an observed read layout and a terminal structure drawn from a figure.
The [first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14320.tsv)
records those distinctions and the remaining limits.

### Checkpoint 14340 retain first-strand identity through split-pool indexing

PETRI-seq now follows one barcoded first strand through both ligations
and displays a duplex at second-strand synthesis. Each printed linker
supports a seven-base retained-side contact and a nine-base incoming-side
contact. Redistributing cells keeps the drawn cDNA state and belongs in
the full preparation view. The open view preserves the barcode regions
through fragmentation and reports their computed Read 1 cycles.

Distinguish a physical index width from an acquired index read.
DMS-MaPseq's native genome-wide protocol establishes the six-base
physical index and the 50-base single-end read. Index acquisition stays
unassigned. SHAPE-Seq's selected demonstration uses an in-vitro RNA
panel, so its native-endogenous source screening does not count as a
first-reading review. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14340.tsv)
records the ten pages and their remaining evidence limits.

### Checkpoint 14360 check the final primer against the unindexed precursor

The M3-seq page shows the original read allocations and the two cell
barcode positions first. Derive the adjacent bead and cDNA contacts
from the printed splint. The final index-PCR contact uses the inferred
full-length single strand before the indexed primer contributes
the sample index. Keep the unassigned occupied primer sites and
individual barcode members visible in the relevant scope.

For the recovered STRT-C1 source, use the author-lab copy of the
published Online Methods to tie the direct single-strand preparation
to its readout. Preserve distinctions between direct, amplified and
reference endpoints in other pages. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14360.tsv)
records sources, limits and verification for the ten reviewed pages.

### Checkpoint 14380 carry barcode linkers through fragmentation

The microSPLiT selected fragment retains its barcode-bearing duplex
interval. Derive the representative library's identifier order from
the first strand, including the intervening linker sequences. The
reference read reaches the first-round barcode in cycles 79–86. The
2019 sequencing report and the later protocol recommendation support
the reference layout. The 2021 supplement still gates exact acquisition.

For alternate molecular outcomes, require evidence of physical
separation before marking them discarded. The nano-CUT&Tag review
leaves the first-tagmentation companion DNA unresolved. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14380.tsv)
records the ten pages and their remaining evidence limits.

### Checkpoint 14400 distinguish kit evidence from the original run

For a protocol with multiple sequenced outputs, show each preparation's
readout separately and connect it to its own retained material. In TARGET-seq
the original run fixes the read lengths. A later procedure using the same
Access Array catalogue number supports the inferred CS2-side cell index.
Keep the original mixed index primers and unresolved exact kit strands
visible beside that inference.

Show deposited read layouts with the scope of the selected sample, and keep
conditional primer-landing calculations in a separate disclosure when the
read assignment is supported independently. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14400.tsv)
records the ten pages, their source limits and how they were verified.

### Checkpoint 14420 use read-through to place the observed library interval

Follow procedural citations before looking for public sequence evidence.
Check the sample and reported processing, then compare disjoint subsets
of matching reads. In DMS-seq, the observed complete linker and
P7-matching continuation orient the sequenced interval relative to the
stop. The study's entire reagent orders, index structure and acquisition
primer remain open. Original circles are a possible separate material
outcome after PCR.

When an original author protocol and the defining paper give different
sequencing settings, put both beside the affected readout. The s3-WGS
review preserves the paper’s cycle schedule and shows the separate
linked-protocol value. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14420.tsv)
records the ten pages and their verification.

### Checkpoint 14440 carry a published example through a pooled route

A reaction pool can contain multiple target products with the same
sequencing layout. Use a published, named example where available and
follow that same molecule from its original mix through the pool to the
indexed library. The MAESTER panel now follows MT-CO1_6547 from mix 4,
using the final article and its figure and primer workbook. Its acquired
mitochondrial mate remains in the sequencing plan while the exact
occupied sequencing-primer site stays open.

Keep sample indexes, cell or molecule identifiers and specimen labels
separate. Report donor geometry or sequencing cycle limits only for
the route that supports them. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14440.tsv)
records the ten pages and their verification.

### Checkpoint 14460 distinguish the original barcode from the sequenced junction

Model a covalent dock using the printed strands. Keep the unlinked copy
and the possible original covalently linked complex distinct. In native
retinal-layer Light-Seq, the author parser skips eight bases after the
barcode constant, and two samples of the deposited run show variable
bases there. Leave the sequenced junction symbolic. Scope the observed
90- and 32-base mates to the sampled run.

Match run settings to the selected preparation of each sample. The
CODEC page distinguishes the native commercial end-repair run from
the ddBTP alternative for the same sample. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14460.tsv)
records the ten pages and their verification.

### Checkpoint 14480 match archive metadata to the displayed preparation

Match an experiment record to its named input and route before deriving
a sample-specific readout. SHERRY's GSA experiment export distinguishes
the 200-ng bulk configuration and its reported 75-base mates from the
HiSeq strand tests and the single-cell kit. The original source figure
defines the two physical index widths independently of instrument
index acquisition. Preserve that distinction in the first view.

A last supported synthesis product can explain what is established
while an original remains inaccessible. Keep MALBAC's missing original
supplement and run-identity limits visible at its PCR endpoint. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14480.tsv)
records the ten pages and their remaining evidence needs.

### Checkpoint 14500 retain known barcode sequence across unresolved junctions

Rechecked the deployed scMNase-seq page against the restarted first-reading
standard. The open view puts both mate assignments above the six molecular
steps. Digestion and recovery, written conditions, other material outcomes,
and independent adapter diagrams are available in closed disclosures.
Keep the checkpoint 13800 baseline. Reopen any signed-off page with a
reported first-reading defect or a change to its assembled default view.
Verify that each known read or index has an open explanation and that a
physical index is distinguished from a reported acquisition.

Keep a source-exact identifier in the retained molecular view when its
covalent connections are still open. In Digital Telomere Measurement,
the barcode remains in the complete capture oligo beside its tether.
The readout identifies the capture side of the nanopore molecule and
distinguishes terminal repeat measurement from subtelomeric mapping.
Keep alternative nick and motor contact models in separate disclosures.

Use sequencing-run evidence only for the experiment it describes. This batch
keeps the original miCLIP paired-end acquisition separate from the
later cycle recommendation, and preserves the documented limits of the
CIRS comparison. The
[first-reading ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14500.tsv)
records the ten pages and their verification.

### Checkpoint 14520 distinguish compatible read layouts from acquired reads

Review native RNA and chromatin library readouts alongside the USER-adaptor
vendor reference. The USER page shows how the hairpin opens and how PCR
finishes both arms and adds both sample indexes. Keep a single molecular
route in the default view and put cleanups, QC, and secondary outcomes
in the full preparation. Where a guide supports several i5 orientations,
state the alternatives next to the readout without selecting one for an
unspecified run. Keep the representative primer contacts and the
founding-cycle limit separate from what the finished library can support.

For multimodal libraries, distinguish the mate used to generate a signal
from an acquired mate unused in that signal's analysis. Keep the two
material routes connected to the molecules shown at readout. The
[checkpoint ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14520.tsv)
records the individual sources, corrections and limits.

### Checkpoint 14540 distinguish the kit endpoint from downstream sequencing

Lead with the template and identifier assignments, then show how the library
reaches that state. Where the named kit stops at a storage or handoff product,
mark that boundary in the open workflow. In DNBSEQ, the kit stops at a purified
circle. The downstream nanoball drawing follows that circle and preserves its
two barcode regions in one complementary repeat. Keep reported read roles
separate from run-specific acquisition and primer placement. The
[checkpoint ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14540.tsv)
records the individual sources, edits and open questions.

### Checkpoint 14560 show how one retained molecule generates the readout

For SMRTbell Express 2.0, place the closed template and consensus readout
before the retained preparation. Show the opposed dA ends, their contacts
with the adapter dT ends and the retained closed product. Keep the primer
footprint conditional on the separate barcoded reference. Fold the full
preparation and loading details and preserve physical material outcomes in
the graph. Use the same first-reading check for the other native libraries
in the [checkpoint ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14560.tsv).

CaBagE remains in the queue. Its downstream native library route lacks an
established sequence interval that would pass the visible-reaction gate.
Revisit that interval from the cited library-preparation originals before
signing off on a compact readout. Review Nextera XT in this checkpoint.

### Checkpoint 14580 distinguish an inferred contact from the retained library

For native nanopore barcoding, keep the inline barcode on the sequenced
strand in the first view. Show how sample-specific barcoding precedes pooling
and motor-adapter attachment. Put the candidate hook in its own closed
comparison. Compute both local contacts from the vendor's printed sequence
contexts, while retaining the actual sealed junction and motor-entry limits.
The [checkpoint ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14580.tsv)
records the individual source scopes and changes.

### Checkpoint 14600 keep the original readout separate from compatible references

For Molecular Pixelation, show the reporter field order from the original
figure and the reported mate lengths together. Label the per-mate field
assignment inferred from the later compatible kit comparison. Follow
the antibody reporter through the two neighborhood transfers and keep
pixel-reagent production in its own closed disclosures. Use the same
check for optical and ex situ readouts when the publication reports both.
The [checkpoint ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14600.tsv)
records the individual scopes and evidence gaps.

### Checkpoint 14620 show physical identifier roles and archived read lengths

For TIRTL-seq, show how PCR I adds the inline plate identifier and PCR II
adds the well identifier. The complementary read directions come from the
published arms. Keep both 151-base mate lengths scoped to the matching
384-well archive record and leave instrument cycles and index acquisition
open. Show separate TCR cDNA classes so the molecular view matches the
computational chain-pairing assay. Apply the same distinction between physical
reporter and observed readout to the optical assays in the
[checkpoint ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14620.tsv).

In PrimeFlow, compare the printed sequence in both orientations against
pinned reference transcripts. The two strings printed under IL-2 match
adjacent IL21 intervals in the antisense orientation. Keep the printed
gene label beside the corrected reference assignment and leave commercial
probe tails open.

### Checkpoint 14640 show which molecule carries an optical signal

For PLAYR, lead with a single verified labeled-probe contact in the repeated
DNA reporter. Put the separate adjacent-probe and circle-priming views after
the retained route. Explain the fluorescence and metal-isotope outputs in
the first view. Keep the representative reporter channel distinct from the
unresolved RNA-binding arm sequences. Use the same evidence distinction for
native repertoire and spatial readouts in the
[checkpoint ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14640.tsv).

For Proximity Network Assay, the published article establishes the v1.0
experiment and its biological mates. The commercial v2 view uses the
versioned manual and matching parser for the internal oligos and masked
index. Keep the two source scopes visible. The catalogue still uses the
preprint DOI. Migrate its defining record to the publication in a later
catalogue pass that also checks existing links and citation data.

### Restart presentation sign-off with the sequencing summary above the route

Use the revised scMNase-seq page as the pilot. With disclosures closed,
read the first screen and follow the retained molecule from recovered
protected DNA to the selected library. The reader should be able to say
what the mates measure, what the PCR index identifies and whether index
acquisition is documented. Keep the adapter reconstruction labelled
at the diagram. A working shortcut to a later readout still needs a
short read and index summary before the workflow. Assay and construct
pages state their own endpoint and how it is read or used.
The [pilot record](../catalogue/curation_rounds/2026-12-08-sequencing-first-restart.tsv)
captures the assembled comparison.

Generate the current queue with
`python3 tools/audit_protocol_presentation.py --site _site --first-view`.
The assembled pilot baseline has 511 built schematics. The triage tool
found 38 pages with a recognized readout after visible reactions and
without an early link. Three pages with a late readout have an early
link. These counts establish inspection priority. The tool cannot
determine whether the early read summary explains the experiment.
Start with reported pages, open bench or reference material, and late
readouts without a shortcut. Then check early shortcuts for a readable
summary above the route, and check remaining pages. Open supporting
sections individually to verify their contents and labels. Group related
reference diagrams behind one closed control. Inspect the assembled
default view again after edits, including sections added during assembly.

Prior ledgers supply chemistry and source findings. Renew presentation
sign-off against the assembled page and record the early read assignments,
starting state, retained endpoint, source limits and disclosures checked.
Track pages revised and pages verified as separate outcomes. Keep private
source repairs in the restoration queue until publication gates pass.
Use bounded batches and the existing push and CI cadence.

### Checkpoint 14660 simplify early readouts on native libraries

The [round ledger](../catalogue/curation_rounds/2026-12-08-sequencing-first-14660.tsv)
records the first batch after the scMNase-seq pilot. For the reported
Chem-seq, MARIO, RamDA-seq and scMethyl-HiC pages, keep the read assignments
and scope of the final-library drawing above the retained route. Fold the
cycle tables, primer calculations and evidence derivations nearby. Keep
source discrepancies visible and state any unresolved index acquisition
beside the physical tag it concerns.

Continue the ranked review of late readouts and the named reader reports.
For multi-output pages, state the purpose of each retained library before
the main route. Give each independent library its own readout and workflow.
Use original sample and run evidence for read assignment whenever possible.
A sample's acquired cycles and the tags physically present in the library
need separate evidence.

### Checkpoint 14680 connect read interpretation to molecular fate

The [round ledger](../catalogue/curation_rounds/2026-12-08-sequencing-first-14680.tsv)
continues the named reports and native contact methods. In DMS-seq, the
display spine now comes from the same graph as the full preparation. It
shows both the RNA template and new cDNA at reverse transcription, the
selection that retains cDNA, and the library produced from that fraction.
Use graph traversal for shortened routes when the material has a continuous
spine. Include material selections and omit recovery steps only when they
preserve the drawn state and remain available in the full preparation.

Keep the observation distinct from what it supports. In ChIA-Drop, a
shared droplet barcode supports co-partitioning, with collisions still
possible. In ChRO-seq, the read start reports the nascent RNA end, while
read-through supports only the observed VRA5-derived interval. In EM-seq,
the original unmodified C becomes U and the corresponding library base
reports T. Keep the two controls visually separate from the sample.

### Checkpoint 14700 keep released strands and read roles distinct

The [round ledger](../catalogue/curation_rounds/2026-12-08-sequencing-first-14700.tsv)
continues first-reading review of transcript, DNA and joint readouts.
In original CEL-Seq, the released antisense RNA starts at the copied
position on the coding DNA and stays physically separate from the retained
duplex. Test the visible gap and the copied interval. In CEL-Seq2, give each
sequenced mate its own reference view and keep the seven acquired i7 cycles
and six-base representative index together in the visible explanation.

For joint profiles, identify the material that supplies each signal and
the identifier that links samples or cells. Keep the independently prepared
library in a labelled disclosure. In scRICA-seq, preserve the published
barcode-length disagreement next to the read it affects. For the next
source round, continue from recorded precise blockers, including the
2012 CEL-Seq kit revision and the 2019 original Adaptase documentation.

### Checkpoint 14720 repair partial graphs before reconsidering publication

The [round ledger](../catalogue/curation_rounds/2026-12-08-source-14720.tsv)
records eight private source repairs alongside PAIso-seq and PRO-seq
first-reading checks. Keep the recovered molecular state at the entrance
to a local reference. In FLAM-seq the primer anchors on the carried
G/I-tailed RNA. In RELACS the shortened USER and PCR view follows the
production graph. Record resolved kit-family roles or confirmed archival
instrument fields separately from omitted historical instructions.

Private builds and paired, visible sequence can establish progress while
a relevant original or necessary native contact remains unresolved.
Before restoration, check the exact remaining inventory and publication
findings again. In pairSEQ, continue from the publisher’s DC1 supplement
with Tables S1–S3 and the delegated extraction and loading originals.
In FLAM-seq, continue from the cited pex-398/v1 original.

### Checkpoint 14740 match archive read spans and recover figure originals

The [round ledger](../catalogue/curation_rounds/2026-12-08-source-14740.tsv)
records eight private reviews and two public readout revisions. The
ac4C-seq and Poly(A)-seq run descriptors fix the deposited application
spans for the identified samples, while instrument cycle masks and
occupied sequencing sites remain separate questions. Keep this
distinction when the methods give a range or a different length.

Check the original attachment identity when the routine source download
omits a figure. The Duplex Pro-Seq article JATS identifies S2 as a TIFF.
The exact file was in the publisher archive through PMC Cloud and is now
registered as a direct source. Inspect the panel and carry its unresolved
contacts forward. Keep an instrument-loading dependency open when that
step remains in the retained graph and the applicable historical
instructions have yet to be verified, as in RELACS.

### Checkpoint 14760 retain library molecules through handling

The [round ledger](../catalogue/curation_rounds/2026-12-08-source-14760.tsv)
records eight private reviews and two public readout revisions.
Carry a resolved representative molecule through purification and
allocation when the original gives no molecular change. The scGR-seq
lectin reporter now reaches sequencing as the indexed duplex derived
from the printed reporter and verified local copy contacts. Its RNA
library remains a separate route.

Use graph traversal to expose consequential physical handoffs. The
AHARIBO view now shows the transferred depletion reaction between
the two PCR stages. A source comparison can establish the kit-family
path while leaving the exact study primer occupancy open. The
footprint preparation retains its own readout and disclosure.

The recovered adductSeq paper supplies the local linker T and copied
genomic A contact. Keep the clicked or ligated marker on the original
substrate when the sequenced daughter copies only the base register.
In scEdU-seq, the printed adapter establishes an 18-base terminal
match and two pre-existing 5′ bases outside that match. Keep the
verified local end geometry while the full historical preparation
remains open.

### Checkpoint 14780 connect source evidence to the retained route

The [round ledger](../catalogue/curation_rounds/2026-12-08-source-14780.tsv)
records eight private reviews and two public first-reading revisions.
For the matched RELACS deposit, separate the mate lengths recorded in
the archive from the index carried by the molecule. Keep historical
loading open. In CLAPS-seq, show one connected route from the selected
extension through PCR. Its archive establishes paired layout and leaves
the exact mate lengths open. In scComplete-seq, record the unassigned
large-cDNA Chromium edition and associated adapter geometry even when
the declared graph passes its native audit.

### Recheck the sequencing-first pilot against the deployed page

The deployed scMNase-seq page already opens with sequencing and six
retained-route reactions. Move its optional settings and primer sites
after the open workflow to keep the readout and its molecular explanation
adjacent. Keep source limits that affect the interpretation next to the
diagram. The full graph, its alternate material outcomes and the scoped
adapter reference remain accessible in their respective disclosures.

Keep the restarted presentation queue separate from source closure. Review
reported pages first, then open secondary material and late readouts in
ranked order. Compare the deployed page and assembled preview when a
report may refer to a different revision. With disclosures closed, check
what each read measures and trace the molecule that supplies it. Open each
supporting disclosure to confirm its named content remains available.
Record the displayed reaction route and unresolved read or construct
assignments. Continue the existing 20-protocol push and CI cadence.

### Checkpoint 14800 keep independent library formats separate in the default view

Start the next audit of multi-library pages by checking each readout beside
its corresponding final construct. Label the preparation followed in the
open route, and give any independent workflow a disclosure named for its
library. Preserve the structured read tables and check the visible read
summary against them. Do not equate archived or inferred read geometry
with an occupied site.

For directional contact assays, name both mapped flanks beside their
read assignments. Introduce a recovered contact as the starting material
when preparing it takes several separate molecular or bench views. Keep
the relevant contact provenance visible and preserve the full native
graph. In ChAR-seq one read crosses the junction. In iMARGI, separate
mates identify the RNA-derived and genomic DNA ends.

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14800.tsv)
records the individual presentations and private source reviews.

### Checkpoint 14820 connect cleavage, enrichment and read interpretation

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14820.tsv)
covers eight public readouts and two private source repairs. Keep both
library roles visible when an assay compares matched samples or modalities.
Use one retained route to explain how the measured feature reaches the
read, with an independent library available by name. An open route can
start from recovered RNA when earlier steps can be explained in a sentence.
Keep the physical size selections and enrichment that determine the readout.

Check an archive against the depicted sample before assigning its spans.
The hydro-tRNAseq replicate 1 record establishes one deposited 101-base
application read. The separate multiplexed replicate establishes its
own inline barcode. Preserve cycle and primer uncertainty for the
matched run. For eCLIP, follow each known cDNA class through attachment of
the N10-bearing adapter, keeping truncated and read-through copies visible.

### Checkpoint 14840 distinguish what the molecule carries from what alignment supplies

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14840.tsv)
records eight public first views and two private source repairs.
For multiplexed libraries, identify which read supplies the shared cell
identity and which tag identifies the sub-library. In SHARE-seq, three
hybridizations assemble the barcode chain and one ligation seals it
before affinity separation. Paired-seq uses distinct release paths for
the cell-matched RNA and accessible DNA fractions.

For genomic end assays, distinguish a physical end from its
interpretation. The read starts in Nagano single-cell Hi-C come from AluI
ends and can flank an interior BglII contact junction. In Circle-damage-seq
the candidate pyrimidine comes from the reference position between mates.
In XR-seq read trimming supplies the lesion-derived insert, and alignment
assigns its genomic strand.

Retain archive statistics under their actual definitions. G4access
deposit means and standard deviations describe variable-length mates and
do not establish fixed deposited spans. Register shared EFetch originals
with accession-specific XML filenames so each replicate remains identifiable.

### Checkpoint 14860 track the precursor across branch and readout boundaries

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14860.tsv)
records eight public first views and two private source repairs.
For multiplexed libraries, state how each read is used before the molecular
workflow. Identify whether the shared key is a nucleus, droplet or tissue
pixel, and distinguish that key from a sample or aliquot index. Show the
shared precursor and preserve independently prepared library branches in
named disclosures. Record a disagreement between the released analysis
workflow and text describing the reads, as in spatial-ATAC-RNA-seq.

For end-mapping assays, explain the reference-coordinate inference next
to the readout and follow the selected strand through library formation.
Keep the original region and the retained inferred counterpart distinct.
In private fCLIP-seq, treat the printed terminal ddC as a physical base
and verify the RT primer contact separately from the PCR primer contact.
For Nano-C, carry the exact conditional splint register into the copied
reference and keep the study kit assignment open.

### Checkpoint 14880 connect measured inserts to the material selected

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14880.tsv)
records eight public first views and two private source repairs.
DRIP-seq maps DNA enriched with RNA:DNA hybrids. DRIPc-seq maps the RNA
through its retained first-strand cDNA. Keep the two interpretations
visible before the molecular route. Follow the material between
selection and sequencing through the full graph, including an unresolved
library-end step when a source leaves its chemistry open.

Use original experiment and run identifiers to check archival lengths.
The 2012 DRIP collection contains both DRIP-seq and a separate DRIVE-seq
experiment. The two selected DRIP-seq runs have distinct deposited
lengths. The 2016 DRIPc-seq NT2 sample provides one 50-base application read.
Archive orientation labels leave native primer geometry open.

For independent control or endpoint libraries, explain each purpose
above the workflow. Preserve the actual total-digest input in ORGANIC
profiling and the separate untreated short-RNA endpoint libraries in
Start-seq. The author GEO family export supplies the sample-level
metadata when the individual SOFT route is unavailable.

### Checkpoint 14900 show read interpretation at the retained endpoint

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14900.tsv)
records eight public first views and two private source repairs.
In ATAC-seq and ChIPmentation, show the selected DNA population entering
production PCR and the analytical aliquot informing it. Distinguish the
matched single-read ChIPmentation run from separate paired configurations.
In mNET-seq, describe the RNA 3′ end referred to by the aligned end of the
opposite-polarity mate. In m6ACE-seq, identify the eight-base UMI and keep
the independent input comparison visible by name.

In contact assays, show the path between restriction-fragment pairing
and the library carrying the junction. The matched Flyamer pronucleus
archive supports two deposited 125-base mates. The historical facility
preparation and primer geometry remain unresolved. In G4-seq, successive
conditions observe the same template. A two-read archive layout and fixed
deposited spans leave the instrument conditions and read geometry
separately scoped.

### Checkpoint 14920 relate copied bases to their original chemical state

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14920.tsv)
records eight public first views and two private source repairs.
For bisulfite and enzymatic conversion workflows, identify what the base
call measures and distinguish the converted physical template from its
newly synthesized copy. In snmC2T-seq, explain the combined DNA and
RNA-derived library and the computational assignment by non-CG
methylation. In ACE-seq, the two matched mouse neuron runs have the same
fixed deposited span, while the 150-cycle kit statement leaves the
instrument cycle mask open.

For proximity assays, keep material selections visible from contact
ligation to the sequenced library. Distinguish the HiChIP antibody
selection from the later biotin enrichment. NG Capture-C also retains
the independent viewpoint and reporter roles after both capture rounds.

### Checkpoint 14940 keep the experiment-specific read claims beside the route

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14940.tsv)
records eight public first views and two private source repairs.
For CUT&Tag, the matched K562 H3K27me3 run's SRA per-read statistics and
archive base total corroborate two 25-base deposited mates. The ENA spot
descriptor retains a different nominal length. Preserve both records and
use the per-read statistics to describe the deposited reads. Index
acquisition and the instrument cycle mask remain separate. For CUT&RUN,
keep the soluble-fraction result distinct from whole-reaction extraction.

Separate the plate switches and molecular changes in combinatorial
indexing. Keep pool and redistribution steps that define each barcode's
provenance. Where the source distinguishes biological mates, dark
intervals and PCR indexes, keep those roles visible and put the detailed
cycle table in a labelled disclosure.

### Checkpoint 14960 trace barcode and conversion products through recovery

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14960.tsv)
records eight public presentation updates and two repairs to disabled
schematics. Place table-level cycle detail behind a named disclosure while
keeping each mate and index purpose visible. In split-pool libraries, keep
barcode provenance and cDNA capture on the retained route. The matched
SPLiT-seq archive reports 66- and 94-base deposited mates. Instrument cycles
and index acquisition remain open.

In methylation workflows, distinguish the converted physical original
from its sequenced copy. Show controls and carrier DNA in independent
molecular groups and keep the sample's selective recoveries visible.
For contact workflows, explain how the paired reads and the relevant
barcode identify a genomic contact or candidate complex, and retain
source-specific size selection and cleanup in the first view.

### Checkpoint 14980 explain the signal and its library before the full workflow

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-14980.tsv)
records ten public first-reading reviews. For fragment-end assays, state
which part of the read is measured and distinguish recurring aligned ends
or tag junctions from sample and molecular indexes. Keep the open route on
the recovered analytical template and the product sent to sequencing. The
shared batch and multimodal renderers can place the individual readouts
before the workflow while preserving the original graph and its supporting
disclosures.

For partitioned libraries, name the read that carries the partition
identifier and identify the genomic or transcript payload separately.
The published Microbe-seq Methods now support the two run layouts. Its
Table S8 and relevant procedural dependencies remain open, so the change
updates the acquisition evidence and keeps the model's revision limits.

### Checkpoint 15000 distinguish the measured library, its controls and the deposit

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-15000.tsv)
records ten public first-reading reviews. For assays with two libraries,
describe what each mate or index measures and how cell identifiers or
matched DNA connect the readouts. Keep the primary retained library route
visible and label the supporting preparations separately. Prefer the
shared renderer's readout placement when it can keep the existing
structured tables intact.

For DIMPLE, the source reports paired-end acquisition. The matched
sorted Kir2.1 run establishes 151 bases for each deposited mate independently
of the instrument cycle mask. Tagmentation, indexed selection and pooling
follow the recovered target amplicon in the first view. Exact adapter
contacts and acquisition of the index reads remain open.

### Checkpoint 15020 identify which library or channel carries each barcode

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-15020.tsv)
records ten public first-reading reviews. For assays with separate receptor,
reporter or expression libraries, state which read reports each identifier
and how the outputs are linked. The original CROP-seq and LIBRA-seq sources
support entries that replace generic read-table fallbacks while historical
primer and cycle assignments remain scoped.

The published TRIP readout distinguishes single-end counting from paired-end
mapping. RNA-derived and genomic counts answer different questions, while
the mapping library's second mate supplies the genomic flank. The published
65–100-base range supports an illustrated upper bound. Individual run
lengths and the original source scope remain open in the review.

### Checkpoint 15040 check the evidence needed to restore private previews

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-15040.tsv)
records separately verified private previews and their remaining publication
holds. Visible sequence and readable diagrams qualify a preview for source
review. Restoration also needs the applicable original methods and a graph
that accounts for the native library.

Where archive metadata identify the sample, record deposited mate lengths
alongside the reported study acquisition. Keep variable lengths as per-mate
statistics. An instrument assignment for a negative control applies to that
control. A period instrument guide explains documented reagent capacity while
the study's selected kit revision and cycle mask can remain open.

### Checkpoint 15060 keep processed read evidence at its documented stage

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-15060.tsv)
records another ten private previews and their restoration holds. Use the
library diagram, acquisition record and downstream analysis to describe
which part of a read is measured. In AHARIBO, archived BAM lengths are
properties of the stored reads. In D-seq, the GEO replicate names a
ten-base trim after adapter processing. That evidence establishes a
processed read interval and leaves instrument cycles and the position on
the intact library open.

Keep the recovered substrate visible before a downstream library reaction
that depends on cleanup or size selection. Where the source provides no
raw run or exact primer contact, record the remaining evidence alongside
the preview. Keep the publication gate tied to the native library.

### Checkpoint 15080 revalidate sequence after choosing the primary route

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-15080.tsv)
records ten updated private previews and their restoration holds. After
folding a reference workflow, apply the visible-sequence check to the
selected library. In FOODIE, the bulk preparation still needs a
source-backed sequence interval on its own reaction path.

Use the per-read archive records when a project summary and a paper
describe different layouts. The matched five-letter SRA records contain
two fixed deposited mates while the ENA project summary labels the
records SINGLE. Cappable-seq's 101-base enriched deposits likewise
describe stored reads. The publication's 100-base acquisition statement
and unresolved instrument cycle mask keep their own scope.

### Checkpoint 15100 resolve source inventory against the selected library

The [round ledger](../catalogue/curation_rounds/2026-12-08-first-reading-15100.tsv)
records ten updated private previews and their restoration holds. The
run-level eTIPb and HyPro-seq records establish fixed deposited lengths
for their selected samples. The HeLa m7G-seq run records give variable
lengths for the populated read. PAL-seq distinguishes the deposited
sequence from the reported sequencing cycles and the separate tail
fluorescence measurement.

For the next restoration pass, give priority to protocols with a named
original or reviewable sequence evidence tied to the remaining publication
hold. Verify that the evidence establishes the native reaction and its
occupied contacts. Count an inventory finding as addressed only when the
original supports the reaction already on the graph or the step belongs
to a separately documented workflow. DRAP3R and HyPro-seq retain one
historical source hold each after this reconciliation.

### Checkpoint 15120 follow citations through to their molecular contribution

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15120.tsv)
tracks the protocols, inspected originals and remaining publication holds.
Compare each predecessor with the selected preparation at the disputed
reaction and the sequenced endpoint. For CLAPS-seq, OG-seq supplies the
labeling strategy and Damage-seq supplies the stalling and read-boundary
strategy. Each preparation uses its own library reagents. The main
CLAPS-seq diagram follows the inferred interval shared by the two kit
models, with the variable outer arms left unassigned.

Use the stored-read statistics for the specific sample and retain the
paper's acquisition statement alongside them. This matters when an archive
reports two populated mates, keeps only one mate, or stores a shorter read
than the paper's instrument output. Use the per-read archive fields and
leave the programmed cycles open when the source provides only a run total.

### Checkpoint 15140 tie the measured interval to the retained molecule

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15140.tsv)
records the selected samples, checked originals and remaining source holds.
When the paper and archive describe a preparation differently, keep both
accounts near the affected diagram. The Yu Poly(A)-seq diagram follows
the published adapter-primed route, records the archived RT description,
and shows how Read 1 traverses the copied transcript toward the tail.
The first HeLa comparison's size fractions have their own scope.

Check read mates against the specimen and deposited run. Keep
sample-specific read lengths separate from generic mapping settings,
and use figure-defined ligation geometry only on the substrate shown
in that figure.

CATS passes for the native R10 preparation after the annotated
custom Read 1 contact was checked against the representative library.
The R10 lane and the separately prepared C39R control have distinct
preparations. The finder lists the verified custom-primer readout.
The exact acquired index roles and allocation of the 77 reported run
cycles remain open.

### Checkpoint 15160 match identifiers to the exact protocol row

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15160.tsv)
records the inspected originals, selected libraries and publication holds.
When an oligo table covers several preparation variants, check the
rendered label and bases together before assigning an identifier to a
sample. For 3′T-fill, the archived `GCCTAA(T)` identifies P7 Mpx 06.
The same six bases appear under Mpx 03 on the separate 3′Internal P5 arm.
The main workflow carries the verified barcode through the representative
PCR product and distinguishes the two stored 101-base mates from the
instrument program.

Record which material a deposit actually contains. A pooled specimen,
an independent control, and one selected library from a series each
support different claims about the retained molecular route.

### Checkpoint 15180 scope archive evidence to the native assay

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15180.tsv)
records which native libraries were selected and which originals verified
their readout. A project may contain multiple assays, controls or library
formats. Match the specimen and treatment through the sample and run
records before assigning per-mate lengths.

For RedaC:T-seq, the two treated wild-type HeLa deposits have fixed
126-base mates. That establishes the deposited layout. The conflicting
library kit names and study-specific adapter contacts remain open.
Check the source scope of the common cDNA operations and retain the
independently prepared comparison library outside the first reading.

The native yeast 5PSeq route passes after checking both PCR footprints
on the representative bead-derived library and verifying the matched
43-base and 44-base deposited mates. The published supplement contains
the production route and local oligo orders. The older associated
manuscript attachment has no identified role in that route.

### Checkpoint 15200 separate instrument settings, deposit and analysis

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15200.tsv)
records the selected samples and the publication holds. Match the specimen,
treatment and library branch before attaching run metadata. A fixed per-read
span can go in the deposited layout. For variable spans, record the run’s
summary separately from the reported instrument cycles. When an archive has
technical reads, retain the archive role until source evidence establishes the
index assignment. A trimming command describes the processed data.

For Slic-seq, a treated HEK293T sample confirms the two deposited mates and
repeats the main Methods adapter orderings. Preserve the supplementary
alternative and state which one the drawing represents. A source
discrepancy can remain visible while the common readout and molecular
route are reviewed. Keep the publication hold when the unresolved
variant affects the illustrated geometry or an applicable cited procedure
remains unread.

The scComplete-seq archive identifies an extra eight-base segment for
the matched large-RNA and hashtag preparations. Keep it as an additional
deposited read until its physical index assignment is established. Use the
same distinction for other deposits, including RADD-seq, where the selected
run stores one 51-base read and the instrument Methods give 50 cycles.

### Checkpoint 15220 revisit reaction gaps on public schematics

Recheck candidates from the historical molecular-state queue against the
current graph and assembled page. Start with reported sequence intervals
that should persist across ligation, copying or cleanup. If the current
model already accounts for the candidate, review the next consequential
sequence or continuity gap on the selected route. Distinguish an
unverified handoff in the paper from a state the renderer drops.
Keep the first view focused on the retained molecule and its readout.

Run independent reviews for DNA-end capture, joint-library workflows and
split-pool identifier workflows. Check each published Methods section and
the most relevant original sequence table first. For older commercial
finishing steps, record the dated predecessor or kit evidence and separate
verified common regions from unresolved study-specific termini. Check the
assembled public pages as well as native tests before the twenty-protocol push.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15220.tsv)
records the evidence and remaining limits for each route. In DMS-MaPseq,
retain the RNA template through reverse transcription and remove it at
hydrolysis. Then check each PCR contact on the strand where that contact
first becomes available. The uninterrupted first-copy path establishes
the derived duplex within the illustrated interval. Polymerase behavior
at the spacer on the original circle remains a separate question.

### Checkpoint 15240 check source-backed routes on held schematics

Prioritize disabled entries that carry a specific adapter, junction or
primer hold. Start with the defining preparation and its original sequence
table. Check the named predecessor or kit against the actual retained
substrate and published version before borrowing a sequence interval.
Use a matched archive record to check acquisition and processing separately
from physical primer placement. Sample reads only after the applicable
cited library methods are reviewed.

Continue the older molecular-state queue in parallel where a documented
page still abbreviates a sequence-bearing transition. Reopen publication
only when the selected route clears the graph, source and first-reading
checks. For any remaining hold, record the exact original, geometry or
acquisition fact that would change the decision.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15240.tsv)
records the selected samples, visible intervals and remaining publication
holds. DIP-CAB-seq illustrates why a completed vendor-family duplex needs
both its physical copying direction and its read direction checked.
The matched archive verifies the 100-base span. The instrument name
differs between the supplement and archive, so each remains attributed.

### Checkpoint 15260 distinguish recoverable historical gaps from open geometry

Check disabled preparations with a named library source, a matching
deposit, or both. Inspect the historical source for the specific use
described by the defining paper. Use archive metadata to distinguish
specimens, preparations and acquired reads. A checked family-level
interval can fill part of a reaction while full native occupancy remains
open. Record the last unresolved dependency in both the audit and the
maintainer catalogue when an older entry has become stale.

Recheck the public targeted and spatial workflow candidates in parallel.
Use exact primers and calculated contacts where the retained intermediate
supports them. Keep independent DNA and RNA branches distinct through the
first reading, including when a shared operation produces multiple
molecular outcomes.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15260.tsv)
records which sequence intervals and acquisition facts were verified.
The Boyle schematic derives both primer contacts after the corresponding
copy becomes available on the conditional route. The historical starting
strand remains open because the later protocol changes the linker and
introduces a strand-removal step. CapSeq separates the 34- and 89-base
deposited spans from instrument settings.

### Checkpoint 15280 distinguish retained molecules from the measurement

Start with the exact native specimen and arm. For held preparations,
check whether the defining source or archive resolves the specific
remaining linker, primer or read assignment. Keep the physical sequencing
molecule, the deposited length and the reported aligned interval distinct.
Document an actual remaining dependency if the selected preparation
cannot clear publication.

For the public candidates, trace each visible molecular diagram from its
producing reaction to the named readout. Use checked local contacts and
show independent molecules in separate groups. Fold analytical branches
and unchanged handling. Prefer one verified continuity or readout repair
over extra diagrams that leave the same ambiguity in the main route.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15280.tsv)
records the native routes and remaining holds. In CAGE the same selected
first strand now passes through end oxidation, cleanup, biotinylation
and RNase trimming before capture. The first-reading diagram identifies
the linker overlap in the read window. The RAMPAGE and HiChIP sample
records establish deposited mate lengths separately from the reported
acquisition settings.

### Checkpoint 15300 trace published identifiers into the retained library

For the selected preparation, check that each displayed read and sample
identifier can be followed to the intermediate that introduced it. Derive
primer contacts from that intermediate and keep each discarded population in
its own branch. Keep a study's index assignment separate from a compatible
vendor-family reference. For held pages, follow the directly cited
historical method and check the matching sample before deciding whether an
open geometry can be resolved.

Check the first reading of the assembled public pages and verify that
the held entries remain excluded. Review both adjacent ten-protocol
ledgers before the scheduled push.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15300.tsv)
records the four public repairs and six held protocols. CAGEscan now traces
both sequencing primers on one inferred end product and identifies the
inline barcode and biological read intervals for the matched I75 deposit.
PLAC-seq follows the paired cut ends through fill-in and capture in a single
retained route. Nano3P-seq and TAPS identify which parts of their readout
are reported and which parts of the final structure are inferred. Keep
the six held pages private while their original-source and geometry
questions remain open.

### Checkpoint 15320 verify read-stream names and mixed aliquot continuity

Review the high-frequency fallbacks on public OAK, ReDeeM, scNOMe-seq
and DOGMA-seq. Trace which input population survives each indexing and
selection step. Keep instrument read and index names distinct from
archive FASTQ names. Compare the lengths only for a matched specimen and
modality. Record discrepancies at the schematic and retain unresolved
native contacts where the checked originals leave them open.

In parallel, review the held duplex-repair, bulk NOMe-seq, Excision-seq,
m6A-REF-seq, FLEP-seq and Proximity-CLIP diagrams for an actual repair
before reconsidering their publication status.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15320.tsv)
records four public updates and six private repairs. OAK now keeps the
possible cDNA background separate from the indexed ATAC duplex and shows
the retinal FASTQ stream order alongside the published run settings.
DOGMA-seq identifies lengths for three matched archive modalities, and
scNOMe-seq ties the reported sample identifier to the GM_3 library.
The duplex-repair clinical route preserves the terminal dA ends. Its
published assay oligos belong to separate experiments, leaving clinical
adapter and primer sequences open and the private page below the visible
sequence gate.

The first-reading ledgers now name 619 of 839 current catalogue entries.
Of the 220 entries outside those ledgers, 212 are disabled, six are
sequencing schematics, and two are construct pages. Count each catalogue
directory once when planning coverage. Give the untouched entries a
first pass before another broad revisit of public pages. Keep concrete
publication regressions and recoverable source blockers in the active
queue. A first-reading ledger entry measures coverage of that pass.

### Checkpoint 15340 audit untouched held routes before publication review

Take the next ten from directories missing a first-reading ledger entry,
prioritizing explicit PCR fallbacks. Start with the actual retained
substrate. Follow it through branch selection, identifier attachment
and sequencing, and scope illustrative primer contacts to the
preparations they represent. Use matched archive metadata to distinguish
technical index files from specimen reads. Preserve an explicit
publication hold wherever a necessary original or occupied molecular
site remains unsupported.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15340.tsv)
adds a first-reading record for ten held entries. SPOTS shows both
amplified molecular classes before fractionation and matches its ADT
archive label to the printed index-read sequence. S1-seq corrects a
duplicated four-base segment in the displayed primer order. SCOPE-seq
separates the RNA sequencing and bead-free lookup record identities.
Methyl-MAPS keeps the supported EcoP15I motif in the native digestion
display while leaving the full CAP oligo and its occupied geometry open.
RAP-DNA has a matched historical readout and retains its publication
hold because the native reaction diagrams still lack a qualifying
fixed sequence.

### Checkpoint 15360 trace staggered ends and separate deposited read roles

Continue the ten-entry first pass on held routes. Prefer direct checks of
the selected substrate, relative cut positions, and the first primer
contact on the correct strand. Preserve both molecular daughters until
the paper identifies a physical workup. Keep a technical or reference
library separate from the selected specimen, and distinguish alignment
or barcode parsing from instrument cycles in the readout.

Review PARE, TAB-seq, O2n-seq, SISSOR, m6A-SEAL, scEdU-seq, MPE-seq,
inCITE-seq, SUGAR-seq and MULTI-seq. Keep first-reading records and
publication gates explicit for each directory.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15360.tsv)
records ten private repairs. PARE now conserves both MmeI daughter
strands and tests a forward primer contact on the first-strand view.
Its five previously declared oligo orders still lack a cached original
for transcription checks. TAB-seq preserves 5caC until conversion and
U until polymerase copying. SISSOR carries its inferred CoRE region
through indexing. TAB-seq and SISSOR remain below the visible sequence
gate. O2n-seq checks the adapter sequence shown in the published
intermediate and carries that region between the two genomic copies
into the selected human target library. The batch also separates
matched instrument and archive read layouts for several barcoding
protocols.

### Checkpoint 15380 distinguish copied DNA from the original capture substrate

Give the next ten untouched held entries a first reading. Prioritize
cases where the graph loses the selected DNA or RNA around a transfer,
enrichment or PCR. Follow the same sequence interval through copying.
Record which covalent modifications belong to the template and which
features persist in the product. Distinguish the paper's instrument
settings from deposited read lengths and distinguish aggregate run
statistics from fixed per-mate lengths.

Review TCC, RIMS-seq, Pu-seq, Repair-seq for neuronal synthesis,
Sprox-seq, SPACE-seq, pairSEQ, TRAPS-seq, scGR-seq and TaDRIM-seq.
Verify both ten-entry batches together before the scheduled push.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15380.tsv)
records ten private repairs. TCC carries the filled HindIII junction
through PCR and gel selection. Its matched archive confirms 40 bases
per mate. scGR-seq checks both compatible read windows on one duplex
and keeps its analytical PCR aliquot separate. TaDRIM-seq retains the
reverse bridge through selection and PCR. SPACE-seq now follows the bead
cDNA into the cited library route. The remaining source, geometry and
visible sequence gates stay attached to their individual preparations.

### Checkpoint 15400 preserve the selected interval through release and amplification

Review ten held entries without first-reading records. Follow retention,
ligation, copying and branch-specific sequencing. Keep tagged
companions visibly separate where a release changes the selected
material. Carry the retained insert through amplification even when its
sequence or terminal primer orders remain open. Check the original
archive read fields before treating a total spot length as fixed mate
lengths.

Review NSCR, CLASH, miCLIP-NSUN2, STAMP, sci-L3-WGS, eSPAN,
Duplex-Pro-seq, ID-seq, RAID and ProtSeq barcode-cycle sequencing.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15400.tsv)
records ten private repairs. NSCR preserves the selected nascent-DNA
interval through its two library paths. Both matched deposits store
50 bases per mate, and the experiment 2 Methods specify 72 cycles.
CLASH keeps the paired RNA-derived arms in the selected sequencing
copy. miCLIP follows the RT barcode region across circularization and
reopening. ProtSeq's versioned file inventory and the Duplex-Pro
study inventory are now cached under distinct JSON identities. NSCR
and eSPAN still lack a qualifying native sequence in a visible step.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15400.tsv)
records ten private repairs. NSCR now carries one selected DNA interval
through RNase release, primer removal and its separate library routes.
Both matched archives have fixed 50-base mates, and the experiment 2
Methods specify 72 cycles. ProtSeq checks the two local bridge contacts
and identifies the exact six-cycle file inventory. RAID distinguishes
its run aggregate from the reported read and index layout. NSCR and
eSPAN retain their native visible sequence holds.

### Checkpoint 15420 retain selected DNA through staged depletion and recovery

Check whether the starting molecule, retained product and reported readout
remain traceable when enrichment, digestion or recovery is represented by
several reactions. Reuse source-supported local geometry and keep exact end
or read assignments open when the selected source scope cannot establish them.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15420.tsv)
covers ten private repairs. Pt-seq follows one selected duplex through both
depletion steps, verifies local contacts on the second PCR input and ties
the read lengths to the matched A549 archive. NGGM carries Code1 through
both indexing reactions. Seq-Scope Expanded links its visible read summary
to the matched public inventory. RiboLace, SMAC-seq, SMRF-seq and SMADD-seq
still lack qualifying sequence in a visible native reaction. All ten
entries remain disabled with source or geometry holds recorded in the ledger.

### Checkpoint 15500 local contacts and the acquired readout

Review CyphRNA-seq, Term-seq, RAG-seq, TSA-seq, H4S47C chemical mapping,
hMe-Seal, Han single-cell TCR phenotype sequencing, PA-m6A-seq, m6A-ORL-seq
and SSiNGLe-ILM for retained sequence and readout. Start with the defining
method and its applicable supplement. Keep the report from an exact matched
run distinct from a study-wide acquisition description and from any sampled
files.

When sequence verifies an internal contact within an anchored primer,
preserve that contact and the carried product interval. A primer extension
claim also needs the terminal footprint on the actual template. For
SSiNGLe-ILM the fixed P5G10 end is complementary on the retained first and
second copies, and Figure 1 supports the local tail contacts. The native
terminal HN and VN registers remain open. If this distinction recurs,
consider a checked internal-contact annotation shared with the reaction
model. Keep extension validation tied to the 3′ footprint.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15500.tsv)
records ten private repairs. SSiNGLe-ILM's matched HiSeq X Ten archive
reports fixed lengths of 140 and 138 bases alongside the paper's PE150
description. The selected H4S47C SOLiD archive records complementary read
roles with fixed lengths of 35 and 25 bases. Term-seq, TSA-seq and H4S47C
still lack qualifying native sequence in a visible reaction. All ten
entries retain their publication holds.

### Checkpoint 15520 follow the selected insert into both library ends

Review the PCR and ligation fallbacks in Bind-n-Seq, Stapleton synthetic long
reads, DAP-seq, LISH-seq, Halo-seq, Gel-seq, Ribo-ITP, LASER-Seq, MapR and
SMM-seq. Start with the physical template entering the fallback. Check
whether a native primer, barcode or insert interval can be retained across the
reaction and followed into the corresponding read. Where a protocol has
multiple preparation paths, check the selected branch against the defining
method before using a commercial comparator or an archive record.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15520.tsv)
records ten private repairs. SMM-seq now follows the six-base hairpin
UMI into the selected amplified insert, and DAP-seq checks an index-primer
contact on the modeled native eluate. The public K562 Ribo-ITP experiment
contains separate fixed 101-base and 60-base runs. The MapR and Halo-seq
routes still lack qualifying native sequence in a visible reaction.
All ten entries retain publication holds.

### Checkpoint 15600 verify which identifiers survive selection

Review Nested Patch PCR, Photoselective sequencing, TOP-seq, time-ChIP,
TAm-Seq, TAmC-Seq, PRIM-seq, HybriSeq, MAESTRO and LABS. For each selected
route, follow the target or tagged molecule into the next reaction and
check which adapters or identifiers survive selection. Separate original
target features from copied tags and sample indexes. Retain a named
source hold when a historical kit or cited method is needed to assign
the native sequence.

LABS demonstrates why the initial template must stay attached to the
represented product through conversion and copying. The whole printed
T7 primer pairs on the selected converted strand, so the extension can
check an actual template and product. For the later RNA-library PCR,
the vendor guide gives compatible end classes and strand selection;
the study-specific terminal footprints and index sequences remain open.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15600.tsv)
records ten private repairs. The original Bowman supplement supplies the
time-ChIP adapter and index-primer family. HybriSeq retains a UMI and three
cell barcodes in a computed primer copy, and its matched archive stores
fixed 81-base and 69-base mates. For TOP-seq and the selected mouse-brain
Photoselective sequencing sample, archive statistics support variable
stored lengths. All ten entries retain publication holds.

### Checkpoint 15620 preserve selected molecules across capture and copying

Review SPIDR, Volumetric DNA microscopy, FLASH RNA-protein interactions,
META-CS, Spatial-ATAC-Hi-C, fixed-cell ClickTags, rG4-seq, Xdrop, XYZeq
and SMiLE-seq. Trace each selected analytical library from its retained
target through capture or copying. Put the sequenced fragment and acquired
identifiers first when the supporting evidence ties them to a retained
molecule. Check tagged companions and independent routes in separate views.
For rG4-seq, compare the selected K⁺ replicate GSM2047247 with the per-read
statistics in SRX1549460. The four NextSeq 500 runs report variable stored
read lengths, leaving the relationship to the reported 150-cycle setting open.
For Spatial-ATAC-Hi-C, the full XML for mouse brain R6 and R8 (SRX30428684
and SRX30428685) lists original R1 and R2 FASTQs and two variable read
lengths per run despite a SINGLE experiment layout field. Follow the
published splitter and the exact file records before describing the
retained barcode and genomic reads.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15620.tsv)
records ten private repairs. Spatial-ATAC-Hi-C now checks both primer
contacts on the selected bead-bound duplex and derives the representative
library from that state. rG4-seq keeps the computed qPCR product in the
analytical well and the retained library in the sequencing stock. The
exact Xdrop TP53 archive identifies variable-length consensus reads.
DAF-seq and epiGBS were deferred from this batch. The ten reviewed entries
retain their publication holds.

### Checkpoint 15700 trace retained library ends through sample separation

Review SPACECAT, Rapture, SAMOSA, D-NAscent, MINCE-seq, MAZTER-seq,
AP-seq, MSR-seq, single-molecule nucleosome decoding, and SHAPE-JuMP.
Start with the selected source-described preparation and separate
analytical comparisons from the library-bearing fraction. Use precise
adapter and primer regions where supported, and match archived read
roles to the chosen sample before connecting an identifier to a read.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15700.tsv)
records ten private repairs. SHAPE-JuMP follows a verified P5b RNA window
into a representative cDNA and compares the reported MiSeq kit with the
matched archive. MAZTER-seq carries the selected cleavage boundary into
the modeled read entry, and MSR-seq follows the capture barcode through
copying while retaining a separate sample-index region. SAMOSA,
D-NAscent, and AP-seq still lack qualifying sequence in a visible reaction.

### Checkpoint 15720 trace read landmarks through cleanup and library handoff

Review MAD-DASH, PhoTag, Hiatt subassembly, PORE-cupine, RAD-seq, PAT-seq,
SiMSen-Seq, NAIL-seq, MASD-seq and ROCK and ROI. Inspect the selected
analytical library, especially where a cleanup or selection might remove
the material that originally supplied a read landmark. Use a matched
archive to scope acquired reads. A retained sequence or biochemical
preparation alone leaves the acquisition role open.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15720.tsv)
records ten private repairs. PORE-cupine shows the inferred ligation contact
supported by the cited Tetrahymena reference terminus. SiMSen-Seq checks both
target primer footprints against the selected hg19 interval. The matched PAT-seq
archive distinguishes the study's 100-base setting from its 101 stored bases.
All ten show sequence in a visible reaction and retain their publication holds.

### Checkpoint 15800 trace read landmarks through capture and first copying

Review Rend-seq, CRAC, APEX-seq, and CircTail-seq first. Their models
already identify a PCR geometry fallback. Compare the selected retained
precursor with the first copying event before assigning a sequencing
primer site. Then review FAIRE-seq, CeFra-seq, Bubble-seq, ini-seq,
SNS-seq, and ChART-seq for equivalent handoffs between an enrichment
product and the library. Keep an enrichment target or capture oligo
separate from a sequence actually represented in an acquired read.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15800.tsv)
records the ten reviews. The inferred SNS-seq kit route checks the
legacy PE2.0 contact and retains both read directions on the modeled
nascent library. Rend-seq checks o231 on a conditional first copy
and reports 50 stored bases for each matched baseline archive run.
The ini-seq archive resolves the run assignments to input, IP-A and
IP-B. CeFra-seq, ChART-seq and ini-seq still need qualifying sequence
in a visible reaction. CircTail-seq received a source-scope review only.

### Checkpoint 15820 follow assayed bases into sequencing

Start with fCAB-seq and RASL-seq, whose current graphs declare
unavailable PCR or ligation geometry. Review Mod-seq, MiGS, Nm-Mut-seq,
m1A-ID-seq, CeU-Seq, m6A-label-seq, 5hmC chemical-label SMRT sequencing
and oxidative DNA enTRAP-seq alongside them. For each selected analytical
preparation, distinguish the native molecule, the reagent-generated
state and the base or signal reported by sequencing. Keep spike-ins,
validation oligos and other independently prepared molecules out of
the default production route unless the source puts them in it.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15820.tsv)
records the ten reviews. fCAB-seq derives a conditional converted template
from the cited mm9 interval and checks both local primer contacts. enTRAP-seq
keeps the spike-in independent and distinguishes the enriched DNA lesion
from the bases copied into the sequenced fragment. MiGS and Mod-seq
tie reported archive lengths to their selected examples. m1A-ID-seq
still lacks qualifying sequence in a visible production reaction.

### Checkpoint 15900 trace selected material into indexed readouts

Start with HyPR-seq, DPC-Seq, mTAG-seq, NICHE-seq, OS-Seq, PADSE-seq and
PIC, whose graphs include unresolved preparation steps. Review NOIR
sequencing, Apt-seq and TruePrime Single Cell in the same round. Check
the selected ordinary analytical preparations, including how enrichment,
compartment, or aliquot is recorded. Keep a molecular tag, a sequenced
barcode, and an index read separately grounded in the matched source.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15900.tsv)
records the ten reviews. PIC follows its RT barcode and UMI through
the retained library, and the matched archive distinguishes the
15-base identifier read from its 45-base mate. OS-Seq keeps the
published target-identifying mate separate from the single genomic
read stored in the matched archive. TruePrime Single Cell checks
compatible period NEBNext read contacts without assigning the
actual GATC kit revision. DPC-Seq still lacks qualifying sequence in
a visible reaction.

### Checkpoint 15920 trace fragment ends and strand-specific read entry

Review original Hi-C, CPT-seq, Click-code-seq, BACS, CapZyme-Seq,
snAP-seq, TRAC-seq, ssDNA-Seq (permanganate), purified-DNA TruePrime,
and the CATCH-IT NGS preparation. Start at the isolated analytical
substrate and check whether the selected fragment retains a chemically
marked end or a copied signature. Match library and reference material
to the source that names it. Where an original describes several
fractions, follow the selected retained fraction through read entry.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-15920.tsv)
records the ten reviews. Original Hi-C shows paired read entry on a
conditional two-ended copy and ties the selected archive to two fixed
76-base reads. snAP-seq and TRAC-seq carry their new read-facing ends
into the library views. Purified-DNA TruePrime has an Ion Torrent
readout and a separate yield assay. TruePrime and ssDNA-Seq
(permanganate) still lack qualifying sequence in a visible reaction.

### Checkpoint 16000 trace retained samples and analytical controls

Review CypherSeq, MEDUSA, DART-seq, RNA Bind-n-Seq, RNA Tagging,
LAF-Seq, PLATO, LoopSeq, DASH and SEQRS. Select a source-described
analytical preparation and distinguish the read that contributes
sequence evidence from identifiers used to group or filter reads.
Check whether the depicted control changes the chemical input, the
recovered fraction or only the interpretation of the readout.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-16000.tsv)
records the ten reviews. LAF-Seq shows both adapter joins and uses the
complementary library strand for the reported read direction. LoopSeq
keeps the instrument readout separate from deposited assembled contigs.
Across the round, control outcomes and detailed handling are available in
closed sections. Study-specific acquisition, unresolved library geometry
and unread originals remain recorded per protocol.

### Checkpoint 16020 trace assay signals into library identifiers

Review plant epiGBS, DAF-seq, GLASS-seq, scG2P, multiplexed HT-SELEX,
peptide reverse translation, and the analytical readouts of CRISPR-DS,
EP-Seq, IPOD-HR and Topo-seq. Start with the selected source-described
analytical sample and follow the physical molecule into sequencing.
Distinguish source-reported sequencing cycles, stored archive lengths
and inferred primer entry. For assays using independently prepared
reference or control libraries, document their sample identity and keep
their reactions in separate views. Check delegated methods before
attempting to resolve open library features from reads.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-16020.tsv)
records the ten reviews. The IPOD-HR supplement and matched archive
report 76 and 75 bases per mate respectively. The Topo-Seq supplement
and manufacturer manual describe different accounts of the first adapter
step. The private pages retain those distinctions. The human duplex
sequencing review ties the readout to an identified specimen run.

### Checkpoint 16100 trace identifiers into analytical comparisons

Review TetTCR-seq, DNA-barcoded pMHC multimers, INSPIIRED, LAM-HTGTS,
CAST-Seq, CAP-seq, PhIP-Seq, TAP-seq, Click display and CFMS mRNA display.
Start with preparation identity, readout and the assignment of barcodes
to the measured signal. Use ordinary analytical samples where a verified
source establishes one. Keep related assays and controls distinct. Record
a source and presentation disposition for any entry where the molecular
route cannot be addressed within scope.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-16100.tsv)
records the ten reviews. TAP-seq now shows a matched unperturbed
mouse bone-marrow sample. CAST-Seq has an exact archived untreated
control and a remaining Methods access blocker. Click display ties
round labels to the four mock-library archive files. The reviewed
pages remain private where the selected readout lacks a verified
molecular preparation or visible sequence.

### Checkpoint 16120 distinguish lineage and cell-state readouts

Review GESTALT genomic recovery, LINNAEUS, CARLIN, TRIBE, ScarTrace,
DNA Typewriter, Record-seq, the original Perturb-seq barcode proxy,
CRISP-seq and Mosaic-seq. Find the source-described analytical samples
and identify separately what the reads report about cell identity,
lineage, expression, and experimental labels. Verify the provenance
of each independent library. When only a non-operational readout or
source review is supported, record that scope and the remaining gap.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-16120.tsv)
records the ten reviews. TRIBE separates wild-type RNA background from
an independent genomic DNA reference. ScarTrace and LINNAEUS retain
separate scar and transcriptome libraries. CARLIN and GESTALT match
archive layouts to named specimens, while read roles remain as bounded
as the sources require.

### Checkpoint 16200 distinguish retained library signals from assay assignments

Review SELECT-seq, SEnd-seq, ESEGA, Repair-seq, Perturb-DBiT,
Calling Card-seq genomic recovery, RGEN-seq, T-Scan, TCR-MAP and epicPCR.
Identify the source-backed analytical sample and keep measured reads,
computational assignments and assay design distinct. Verify acquisition
claims from the exact selected deposit when applicable. Retain the
source and publication gaps for entries where only analytical or
non-operational scope is supported.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-16200.tsv)
records the ten reviews. ESEGA links the selected analytical sample to
its single stored read field and preserves the published read-merging
statement. SEnd-seq keeps the reported cycles and deposited lengths
separate. Repair-seq and Perturb-DBiT identify the archived control
libraries used in their readout reviews.

### Checkpoint 16220 verify readouts and construct boundaries

Review CRISPR-MIP, CRISPR Circle-seq, in4mer, CHyMErA, DropSynth,
MEGAWHOP, ET-recombineering, LiGA, silent cPTM phage encoding and
Phage-ATAC. Check the existing source and display boundaries first.
For construct entries, clarify the retained endpoint and whether the
source reports a separate analytical readout. For sequencing entries,
verify what the read represents at the source-supported level. Record
the scope and disposition where methodological detail remains open.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-16220.tsv)
records the ten reviews. The construct checks distinguish the delivered
DNA from independent validation. CIRCLE-seq and PHAGE-ATAC link
non-operational readouts to selected archive records while preserving
uncertainty about the physical interpretation of stored read fields.
The existing catalogue dispositions remain in place.

### Checkpoint 16300 verify the remaining first-reading dispositions

Review ARTIC tiled amplicon sequencing, INSIGHT, CirSeq, LAMP-Seq,
LamPORE, BAsE-Seq, ClickSeq, COMRADES, CIDER-Seq and dRNA-seq. Verify
publication identity, assay scope and non-operational readout evidence.
Keep archives and controls assigned only to the source samples they
represent. After this batch, reconcile unique first-reading coverage
against the whole catalogue and extract outstanding source, molecular
and presentation obligations separately from the coverage count.

The [round ledger](../catalogue/curation_rounds/2026-12-10-first-reading-16300.tsv)
records the final ten entries in the first-reading queue. ClickSeq now
separates the original host-read assignment from a later, independently
archived fly transcriptome comparison. The other reviews verify the
source or catalogue disposition within their recorded limits. No
publication status changed in this round.

### First-reading coverage and remaining work

Checkpoint 16300 matches all 839 catalogue directories against 1,387
records across 125 first-reading ledgers. Every entry has a source-review
record. Of those reviews, 22 are marked reviewed, one has an accepted
missing-information claim, 477 are in progress and 339 are blocked.
Across 481 protocols, the open-source report identifies 73 available,
27 unread and 937 unavailable checklist entries. Use
`python3 tools/audit_protocol_sources.py --open-sources` to retrieve
current source locators and their recorded dispositions.

The catalogue contains 513 public schematics, one work-in-progress
entry and 325 disabled entries. The restoration snapshot finds 314
locally built previews among the disabled entries. Of these, 242 show
sequence in a visible reaction. The restoration queue flags 120 of
those 242 without a recorded source blocker. Each candidate still
needs its graph, procedural sources and assembled page checked before
changing its catalogue status.

The static inventory finds direct `PCRGeometry.unavailable()` calls
under the tools directories of 265 documented and 201 disabled
entries, and direct `AdapterLigationGeometry.unavailable()` calls in
54 documented and 86 disabled entries. A direct call identifies a
review candidate. The selected graph and source evidence determine
whether that call is reachable and whether a conditional or exact
molecular contact can replace it. Check the public presentation queue
with `tools/audit_protocol_presentation.py --first-view --site _site`
and the disabled queue with `--restoration-queue`.

### Next batch test publication candidates against their remaining holds

The assembled-page heuristic flags seven published readouts that
follow visible reactions without an early readout link. Begin with
Direct-seq and ECCITE-seq, where the analytical readout can be checked
in the default view. Review 2b-RAD, 3′READS, 6mACE-seq, AHARIBO,
APEX-RIP, APT-seq, Aza-IP and BisDRIP-seq as restoration candidates.
Check each selected ordinary analytical example against the latest
source ledger and its native publication findings. Prioritize a specific
open requirement that can be verified from an available original.
Rebuild and compare the assembled default view before changing any
catalogue status.

### Checkpoint 16320 publication follow-up

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16320.tsv)
records ten follow-up reviews. Direct-seq and ECCITE-seq now show
their sequencing assignments before the retained molecular workflow.
The eight restoration candidates have clearer readouts or better
supported molecular views. Each still has a native source or geometry
hold, so all eight stay disabled. This round adds no directories to
the 839 already counted in the first-reading pass.

### Next batch test specific restoration requirements

Review BisMapR, BL-Hi-C, CAPP-Seq, Cappable-seq, CapZyme-Seq, CAT-ATAC,
CC-seq, Circulome-Seq, Constellation-Seq and CypherSeq. Use each
candidate’s current graph and source checklist to select one open
requirement that the available originals could resolve. For candidates
without a usable private schematic, begin with the defining preparation
and its readout evidence. Record the applicability of any method source
and use matching archive metadata only for the sample and run it
describes. Recheck native holds and the assembled default view for
any proposed restoration.

### Checkpoint 16340 restoration review

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16340.tsv)
records ten disabled candidates. This batch used two approaches to
advance incomplete workflows. Primary method and figure evidence
constrained depicted molecular contacts. Exact archive records scoped
read lengths and platform to specific samples. Readout tables distinguish
the reported run, the selected deposited fields and inferred roles.
Missing native contacts and outstanding source checks remain explicit.

### Next batch resolve native library boundaries

Review Damage-seq, DNTR-seq, DNase-seq (Boyle 2008), DNase Hi-C,
DLO Hi-C, DREAM, Duplex-Repair, Duplex Pro-Seq, easyCLIP and DAP-seq.
Check the historical adapter, preparative junction or primer contact
that gates the selected retained pathway. Within the source cap,
prioritize exact figure and ordered-oligo originals over general
kit comparisons. Keep a matched archive separate from a reported
procedure if the native reaction or read layout differs. Rebuild and
check each finished candidate in the assembled default view.

### Checkpoint 16360 original supplements and native library boundaries

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16360.tsv)
records ten restoration candidates. Official copies of the defining
Damage-seq and DAP-seq supplements resolved previous access problems
and provided direct evidence for the adapter and primer assignments.
Keep the checked geometry scoped to the molecules shown. The recovered
molecular structures and reported readouts do not cover every native
contact, historical reagent or acquisition setting.
All ten entries remain disabled.

### Next batch resolve historical oligo and preparation evidence

Review D-NAscent, D-seq (Draycott 2022), DPC-Seq (Tg enzyme trapping),
DPC-seq (endogenous crosslinks), DSB-Seq, epiGBS, eSPAN, eTAM-seq,
Excision-seq and ESEGA. Start with linked supplements and corrections
that could establish the next molecular boundary. Match platform and
sample before reporting deposit fields, and check the published route
where a historical stock or read workflow differs from a later comparator.

### Checkpoint 16380 original eSPAN procedures and archive matching

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16380.tsv)
records ten restoration candidates. The original eSPAN supplement is now
available through publisher and BioStudies copies. Archive comparisons
establish which deposited preparations apply to the displayed route.
Several readouts now distinguish a reported assignment from a stored
field or analytical quantity. Source, sequence visibility or geometry
requirements remain open, so all ten entries stay disabled.

### Next batch resolve historical fragment and read assignments

Review FAIRE-seq, fCAB-seq, fC-CET, FLEP-seq, FLAM-seq, enTRAP-seq,
EP-Seq, FOODIE, FLASH and fCLIP-seq. First inspect the defining article
and linked chemistry supplement for each selected route. Prioritize a
historical adapter, primer, or read assignment with an identified
original. Check separate preparation and analysis branches against the
matched sample metadata before changing a native claim.

### Checkpoint 16400 published supplements and readout assignments

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16400.tsv)
records ten restoration candidates. The original fCAB attachments are
available through BioStudies. The methods supplement supplies the
endogenous library’s readout and primer orders. Read descriptions across
the batch now distinguish reported settings, stored fields, and
inferred or calculated analytical roles. Native stock, contact, and
source requirements remain open. All ten entries stay disabled.

### Next batch resolve historical fragment preparation

Review G4access, G4RP-seq, G4-seq, GBS, Gel-seq, Hi-C (original), hiCLIP,
HiDEF-seq, HELP-tagging and hmC-Seal. Check the original order tables
and source figures for the native fragment or capture boundaries.
Make the read roles visible before the open reaction sequence and
keep evidence from independent controls tied to the protocol it describes.

### Checkpoint 16420 historical instrument and archive assignments

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16420.tsv)
records ten restoration candidates. The original Hi-C Supporting
Online Material now supports the cleanup and retained preparation.
The G4-seq instrument script establishes which primer channel is used
before the first read and at turnaround. Original archive records
distinguish stored read fields from analysis tags, comparison libraries
and reported acquisition. All ten entries stay disabled while native
source or geometry requirements remain open.

### Next batch resolve historical amplification and readout evidence

Review GLASS-seq, HAC-seq, Halo-seq, Histone H4S47C chemical mapping,
Holo-Seq, HybriSeq, HyPR-seq, HyPro-seq, hyRAD and ID-seq. Begin with
original figure and oligo evidence for the molecular boundary
limiting each current preview. Check archived data descriptions
against the source preparation and preserve independent control or
reagent views separately from the retained pathway.

### Checkpoint 16440 archived identifier assignments and instrument guides

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16440.tsv)
records ten restoration candidates. The original HyPR-seq worksheet and Figure S2 distinguish the
representative amplification and readout assignments from the printed
Methods and archived fields. The SOLiD 4 guide and ID-seq PKIS barcode
tables support specific primer and sample assignments. The hyRAD audit ties the
capture and library operations to their original methods and keeps
independent reference and captured library branches visible.
The remaining requirements stay open and all ten entries stay disabled.

### Next batch resolve historical amplification sources

Review ICE-seq, ini-seq, inCITE-seq, iSeq, LABS, LACE-seq, LAF-Seq,
LASER-Seq, LISH-seq and LoopSeq. Check the original ordered oligos
and library-end figures before inferring an exact contact. For
independent control or reference libraries, tie each read description
to its own sample and state any disagreement with the study acquisition.

### Checkpoint 16460 historical kit indexes and sample-specific readouts

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16460.tsv)
records ten disabled candidates. The LoopSeq v1.7 manual supplies all four pool
indexes and supports a visible P1 interval. The corresponding archive stores
assembled contigs. The ini-seq historical guide supports an inferred blunt and
dA-tailed intermediate while the actual adapter and primers remain open.
The inCITE-seq published Methods distinguish the gene-expression, hashtag
and antibody-derived library preparations. The LABS comparison and H01
archive describe separate read lengths. All ten keep their publication holds.

### Next batch resolve modification and enrichment readouts

Review m1A-ID-seq, m1A-MAP, m1A-seq, m6A-REF-seq, m6A-SEAL,
MAD-DASH, MAPR, MAZTER-seq, Methyl-ATAC-seq and MethylCap-seq.
Check the source that establishes each modifier-sensitive operation
and the matching acquisition. Trace the retained molecule from the
selected chemical change to the read or mismatch used for the call.
Check kit revisions and delegate originals before drawing an exact
library boundary or sampling public reads.

### Checkpoint 16480 from molecular selection to observed reads

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16480.tsv)
tracks ten disabled candidates. The MapR archive supports two read windows
from one pair mapping to XIST. The library diagram uses those windows
with schematic flanks and open adapter geometry. m6A-REF-seq and
MAZTER-seq distinguish archived lengths from instrument cycles and
explain the meaning of aligned fragment boundaries. MAD-DASH now
follows an intact small-RNA library duplex through adapter-dimer
depletion and ties the readout to the matched brain sample metadata.
All ten retain their publication holds.

### Next batch resolve methylation assignment and fragment boundaries

Review Methyl-CODEC, Methyl-MAPS, Methyl-seq (Brunner), Methyl-SNP-seq,
MethylSaferSeqS, MINCE-seq, Mint-ChIP, Mod-seq, MSCC and mTAG-seq.
Check the source that establishes strand assignment and where each
sequencing signal originates. Trace enrichment, physical fragment
boundaries and chemical conversion independently. Apply study-specific
adapter or read evidence only to the preparation it describes.

### Checkpoint 16500 matched historical runs and read interpretation

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16500.tsv)
tracks ten disabled candidates. The original Henikoff supplement and
Illumina sequence table establish a conditional PCR comparison for
MINCE-seq. Brunner's adult-liver and MSCC's forward HpaII run records
resolve which libraries the archived statistics describe. Methyl-CODEC
now follows the native C-to-U-to-T transition and shows how the protected
and converted mates support cytosine methylation calls. Archive metadata
for the selected hydroxy-dCTP sample still leave the deposited cycles
open. Native molecular and source holds remain.

### Next batch resolve read direction and identifier assignment

Review MULTI-seq, NAD captureSeq, NAIL-seq, nanoNOMe, NanoStrand-seq,
NEAT-seq, NICHE-seq, Nm-Mut-seq, NOIR sequencing and NOMe-seq (bulk).
Verify which library or channel carries the identifier or chemical
signal before assigning its read position. Check actual substrate and
read direction when the source reports multiple preparations.

### Checkpoint 16520 companion libraries and channel assignments

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16520.tsv)
tracks ten disabled candidates. MULTI-seq now uses the archive-named
Chromium Rev C guide for the companion CMO gene-expression library and
keeps its 26/98/8 stored blocks separate from the tag library's 26/10.
The recovered NICHE-seq supplement establishes the steady-state
library sequence of operations and identifies delegated sources still
to review. NanoStrand-seq now shows a documented two-barcode example
with its own cell identity. Nm-Mut-seq traces the selected modification
signal through the restrictive and permissive branches. All ten keep
their documented publication holds.

### Next batch resolve chemical read signals and fragment recovery

Review NOMe-HiC, NSCR, OG-seq, OS-Seq, o2n-seq, PADD-seq,
Paired-Damage-seq, PAL-seq, PARE and PAT-seq. Check the cited
source for the selected molecule's end, conversion or capture step.
Use the corresponding preparation to distinguish a chemical event
from the reported base, stop, tag or fragment boundary.

### Checkpoint 16540 chemical and physical read boundaries

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16540.tsv)
tracks ten disabled candidates. The original PAL-seq author protocol
identifies the sequencing primer class and the washes between tail
extension and insert sequencing. The paired NOMe-HiC archive records
establish which DNA and RNA mates were stored for the selected replicate.
The exact PADD-seq archive identifies the fibroblast preparation. PARE's
BioSample connects the wild-type tissue to the original project record.
Its five oligo orders were checked in the advance-online Methods. The
local text guard still needs that original in the cache.

### Next batch resolve capture and measured sequence intervals

Review PADSE-seq, PA-m6A-seq, PIC, Poly(A)-seq (Yu2020), ProximID,
Proximity-CLIP, Pu-seq, RADD-seq, Rapture and REAP-seq. Trace which
capture or conversion produces the retained library, and distinguish
the reported read interval from the source substrate or readout proxy.

### Checkpoint 16560 capture and companion readouts

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16560.tsv)
records ten repairs to disabled previews. The recovered PA-m6A-seq
supplement places UV exposure and the first RNase step before bead
capture. REAP-seq now documents the two matched PBMC libraries
separately, with a 98-base deposited mRNA block and an 8-base protein
index. PIC tracks the parental DNA through its removal and shows the
RNA fragmentation before final reverse transcription. The
Proximity-CLIP archive distinguishes intact and footprint libraries.
Rapture accounts for the final PCR catalyst class and clarifies the
mate roles. The cited adapter workbook and exact PCR contacts remain open.
The ten entries still carry publication holds.

### Next batch connect RNA and DNA signals to library ends

Review RBS-seq, rG4-seq, RDIP-seq, RELACS, Replicon-seq, Rend-seq,
Ribo-ITP, RiboLace, RIMS-seq and RNP-MaP. Start from the defining
source and the selected sample. Verify what survives each conversion,
fraction selection or cleanup, then establish which library ends
and read orientations the original chemistry supports. Keep
instrument cycles and archived read blocks distinct.

### Checkpoint 16580 library ends and retained fractions

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16580.tsv)
records the selected sources and remaining holds. The original RiboLace
Table S2 supplies its ordered linker, RT primer and indexed PCR primer
candidates. The listed RT primer's annealing site remains open.
Replicon-seq Methods S1 establishes distinct DNA recoveries before and
after ligation for the selected yeast library. Rend-seq shows the
linker-bearing RNA isolated by PAGE as the input to reverse transcription.
The rG4-seq graph carries both primers and the polymerase from the single
reported PCR mix through the modeled stages.

### Next batch connect analytical selection to sequenced molecules

Review RNA Bind-n-Seq, RNA-BS-seq (Squires2012), RNA Tagging, RoCK and ROI,
RRBS (Illumina), S1-seq, SAMOSA, sc-rDSeq, scComplete-seq and scEdU-seq.
Start from the selected sample, trace the material retained during
selection and recovery, then assign the read or index that reports the
feature. Keep experimental comparisons scoped to their own libraries.

### Checkpoint 16600 selected fractions and archive fields

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16600.tsv)
records the ten repairs. The recovered BD WTA protocol specifies the
primary and indexed library cleanups for RoCK and ROI. The selected
colon model now carries the reported capture and ROI contributions.
The exact sc-rDSeq PC9 archive separates stored mate lengths and
instrument identity from the paper's acquisition description.
scComplete-seq traces the short-RNA branch as one workflow, and
scEdU-seq accounts for the parental DNA entering DNase treatment.
The two original CELF1 records identify the input and bound
RNA Bind-n-Seq libraries separately.

### Next batch resolve locus, molecule and compartment assignments

Review S1-END-seq, ScarTrace, scG2P, scGR-seq, sci-L3-WGS, SCOPE-Seq,
Seq-Scope-eXpanded, SHAPE-JuMP, SHARC-exo and SEQRS. Check which
template, identifier or contact survives the production workflow.
Keep the analytical interpretation and any separate comparison
or control library scoped to the source that establishes it.

### Checkpoint 16620 molecule, locus and read assignments

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16620.tsv)
records the ten repairs. SCOPE-Seq traces the bead identifier from
captured RNA into cDNA and checks the custom Read 1 contact on an
inferred library strand. The sci-L3-WGS work now uses the published
article and Table S5 original. The recovered scG2P workbook identifies
target coordinates and sample metadata. scGR-seq and Seq-Scope-eXpanded
now distinguish the selected preparations' published structure from
their exact archived mate lengths.

### Next batch follow molecular identity through cleanup and readout

Review SiMSen-Seq, Single-cell TCR/phenotype sequencing (Han),
Single-molecule nucleosome decoding with on-surface DNA sequencing,
SISSOR, SLIC-CAGE, Slic-seq, SMAC-seq, SMAdd-seq, Smart-seq-total
and SMASH. Trace the selected source's molecule after each split,
cleanup or amplification. Check how the resulting sequence or
identifier is assigned to the analytical output.
Start the fallback review with SISSOR, SLIC-CAGE and SMASH. Each has
four explicit unavailable-geometry or unspecified reaction calls in
its model.

### Checkpoint 16640 cleanup and molecular identity

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16640.tsv)
records the ten repairs. The nucleosome model now carries the same
tethered DNA through primer-site exposure with separate cleavage
products. SLIC-CAGE shows both carrier-depletion stages and separates
the 50-cycle acquisition from the 48-base archive. SMASH now follows
one connected concatemer route. SiMSen-Seq now shows a member of the
published plasma panel in its selected example.

### Next batch resolve molecular identity across analytical branches

Review SMiLE-seq, SMM-seq, SMRF-seq, snAP-seq, SNS-seq, SPACECAT,
SPOTS, Stapleton synthetic long reads, Spatial-ATAC-Hi-C and
Spatial Hi-C-RNA. Resolve the material selected for sequencing,
the read that identifies it, and any distinct physical or
computational role assigned to a companion fraction.

### Checkpoint 16660 companion library continuity

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16660.tsv)
records the ten repairs. Spatial Hi-C-RNA carries the contact-DNA
interval and the RNA primer's UMI into their respective indexed
libraries. The matching mouse-brain archives confirm separate
paired libraries. The snAP-seq and SNS-seq records establish fixed
stored lengths for their selected samples. SPACECAT now separates
the RT and Klenow nucleotide stocks and shows the first ISPCR copy.
The published SMRF-seq oligo workbook supports a checked FUS primer
contact in the selected endogenous example.

### Next batch resolve lesion, capture and sequence assignments

Review Sprox-seq, SSB-Seq, ssDNA-Seq (permanganate), ssGap-seq,
SSiNGLe (Illumina), Subassembly (Hiatt), SUGAR-seq, TAB-seq,
TAm-Seq and TAmC-Seq. Follow the selected fragment from its source
and verify any change to the ends, adapters and identifiers. Keep
the assay's reported read signal and physical molecule distinct.

### Checkpoint 16680 fragment ends and processing scope

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16680.tsv)
records the ten repairs. SSiNGLe checks both degenerate anchor
contacts and records exactly what the released prefix-filter
scripts establish. The recovered TAB-seq Methods move the controls
before sonication. The published permanganate Methods give the
alignment input length separately from the native Raji archive's
stored length. The recovered Subassembly records distinguish
the environmental short-read and tag-pairing libraries.

TAm-Seq assembles its primer orders from Table S1 target arms and
separately printed handles and indexes. The existing source guard
checks a contiguous order, so this batch verifies the individual
printed components in the protocol suite. If other protocols need
the same check, represent the ordered components with their own
source locators and verify that they assemble to the displayed oligo.

### Next batch trace readout through capture and modification

Review TaDRIM-seq, TCC, TERA-Seq, Term-seq, TIF-seq, time-ChIP,
TOP-seq, TRAC-seq, TRAPS-seq and TSA-seq. Trace the selected
molecular fragment from capture or modification to the sequence
used in analysis. Establish which identifier or modification
belongs to the final library and which observations come from
the archive or from subsequent computation.

### Checkpoint 16700 physical termini and assigned reads

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16700.tsv)
records ten updated previews. The recovered Term-seq supplement
supports both ligation donors and the checked RT contact. Its
library table leaves the three selected run accessions blank.
The recovered Bowman workup identifies the time-ChIP predecessor
repair and recovery operations, while the exact TSA-seq records
distinguish stored read length from instrument cycles. The TIF-seq
view follows the retained junction into a sequenced duplex.

ECCITE-seq's default view was reopened after reader feedback.
Each library now has one sequence diagram and the primer table
is folded. A single antibody-tag example covers the shared PCR.
The historical 10x guide supports an inferred gene-expression
duplex and separate read directions. The original paper still
does not identify the kit revision.

### Next batch finish this disabled queue and recheck reader-reported layouts

Review UCAPS-seq, uvCLAP, volumetric DNA microscopy, Xdrop and XYZeq.
Use the remaining five places to recheck Chem-seq, ChRO-seq,
DMS-seq, MARIO and scMNase-seq as assembled public pages. Verify the
named original molecules, known bases, alignment of actual duplex
contacts, and continuity into sequencing. Where multiple examples
share the same chemistry and readout, open one representative
example and keep the additional source variants in the notes.

### Checkpoint 16720 standalone pairing and public readout

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16720.tsv)
records five public-page rechecks and five disabled previews. Chem-seq
shows the fixed archived Read 1 and links directly to the inferred
Solexa orders. MARIO shows its two unknown RNA-derived intervals as
paired sequence of schematic width. Standalone Scene diagrams now
preserve the same pairing metadata used by reaction states. A
regression test checks a one-base contact across a spacer row.

### Next batch revisit disabled protocols with specific source targets

Review 3′T-fill, 5hmC chemical-label SMRT sequencing, aa-tRNA-seq,
ac4C-seq, adductSeq, AP-seq, APEX-seq, Bind-n-Seq, Bubble-seq and
CeFra-seq. These entries have recorded first passes and were outside
the recent publication-follow-up series. Start each review from the
named source or modeled intermediate already in its record. Recheck
whether that evidence fixes the actual precursor, library contact or
read assignment that blocks publication.

### Checkpoint 16740 copied anchors and read coordinates

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16740.tsv)
records the ten repairs. The 3′T-fill model now carries the actual
IUPAC complement of the VN anchor into the duplex and marks where
the polymerase starts Read 1 after the unlabeled fill. APEX-seq
tracks the strand that physically carries uracil. Bubble-seq keeps
technical-lane prefixes and archived read lengths distinct.

When a sequence class governs a reaction boundary, compute its IUPAC
complement explicitly and verify that the modeled class supports the
stated reaction. The plain complement helper preserves unsupported
letters for schematic placeholders, which let the 3′T-fill anchor
appear unchanged on its complementary strand.

### Next batch trace selected strands and delegated library preparation

Review CAP-seq (RNA proximity), CATCH-IT (NGS preparation), CeU-Seq,
CHART-seq, ChIP-exo, circTAIL-seq, CLAPS-seq, CLASH, Click-code-seq
and cP-RNA-seq. Prioritize each named original or demonstrated
junction that can resolve a remaining publication hold. Follow
ligated, released and copied material through the selected endpoint,
keeping inferred support separate from study-specific reagent identity.

### Checkpoint 16760 retained strands and review rules

The [round ledger](../catalogue/curation_rounds/2026-12-10-publication-followup-16760.tsv)
records nine reviewed previews. circTAIL-seq was deferred at the
user’s request and remains disabled. The new review rules in
`AGENTS.md` and `DESIGN.md` apply to every reviewed protocol,
including disabled previews. The CATCH-IT preview uses one primary
read-direction diagram and keeps the primer table in a disclosure.
The CHART-seq and ChIP-exo repairs use a versioned RNA reference and
the recovered detailed procedure, respectively.

### Next batch follow the retained library into readout

Start with CPT-seq to complete the next 20-protocol push. Then review
CRAC, cyPhyRNA-seq, DAF-seq, dip-CAB-seq, DM-seq, Nano-C, nested
patch PCR, NGGM and Pore-Cupine. For each, locate the specific
source or contact that could resolve the recorded hold. Keep the
selected molecule, its read assignment and any companion material
traceable in the assembled view.
