# CaBagE — Cas9 protection followed by background exonuclease digestion

Wallace et al. (2021), *CaBagE: A Cas9-based Background Elimination strategy for targeted, long-read DNA sequencing*. [Published article](https://doi.org/10.1371/journal.pone.0241253).

## Bounded source pass

The published article, Methods and the two published review/response attachments
were inspected on 2026-10-28. This is a capped pass, not an exhaustive source review
or an accepted missing-information audit. Originals remain in the external source
store under `sources/cabage__10.1371+journal.pone.0241253/`.

- 🟢 `journal.pone.0241253_PMC8031414.xml.txt`, Introduction paragraphs 73–77,
  Results overview 81–90, and Methods 198–226 establish the molecular workflow.
- 🟢 `journal.pone.0241253_supp_pone.0241253.s007.docx.txt` is the published
  referee report, not a bench protocol. Its comparison of nCATS and CaBagE was
  inspected; it is not the authority for experimental reagent choices.
- 🟢 `journal.pone.0241253_supp_pone.0241253.s008.docx.txt`, author response to
  reviewer 1, acknowledges the earlier Negative Enrichment strategy and explains
  the scope of the paper's amended novelty claim.
- The full-bundle oligo scraper was run. Hits from the downloaded superseded
  preprint were excluded from active chemistry. The article identifies S1 Table
  as the guide/target-sequence table; its original XLSX was inspected in the follow-up model pass (S1 Table, all
  guide rows and gBlock entry). No claim of absent guide sequences is made.

## What distinguishes the chemistry

🟢 Two Cas9–guide complexes flank the target in **PAM-in** orientation. Their
stable association with the cut DNA protects the target from an exonuclease mixture.
Exonucleases I, III and lambda deplete susceptible background substrates before
Cas9 is released by heating. This is physical depletion of background DNA within
the reaction, followed by bead recovery; it is not nCATS's selective adapter
ligation after dephosphorylation. Degraded background products remain in the tube
until the cleanup. The method is PCR-free.

## Published native-DNA branch

1. 🟢 The genomic DNA is pretreated with NEB FFPE Repair Mix M6630S, using the
   manufacturer protocol for other user-supplied library reagents. This reduces
   nicks that could expose desired fragments to exonuclease. Exact repair chemistry
   is delegated to that named reagent and was not independently resolved here.
2. 🟢 Cas9 and guides are preassembled in CutSmart buffer at 25°C for 10 minutes.
   The source reports a roughly 10:10:1 Cas9:guide:target molar ratio and cleavage
   at 37°C for 15 minutes. S1 Table gives locus-specific guide sequences. The model records
   the C9orf72 examples without inventing a target/reference sequence.
3. 🟢 Add Exonuclease I (40 U), Exonuclease III (200 U), and lambda exonuclease
   (20 U) immediately after cleavage; incubate at 37°C for two hours, then 80°C
   for 20 minutes. The Results describes the heat step as both exonuclease
   inactivation and Cas9 dissociation.
4. 🟢 Add dATP and Taq DNA polymerase M0267S; incubate at 72°C for five minutes
   to A-tail the exposed target ends. The article calls its dATP stock “10mm”;
   the current model does not rely on interpreting this typography as a numerical
   concentration specification.
5. 🟢 Ligate adapters from **SQK-LSK109**, using its ligation buffer and adapter
   mix plus Quick T4 ligase E6057, for ten minutes at room temperature.
6. 🟢 Recover with 0.3× AMPure XP beads and two **Short Fragment Buffer** washes,
   then elute. Do not silently substitute nCATS's Long Fragment Buffer. The recovered S1 Figure compares SFB and LFB.
7. 🟢 Sequence on MinION **R9.4.1**, with the LSK109 sequencing-buffer, loading-bead
   and sequencing-tether mixture, for 48 hours. Reads are native-DNA pore reads,
   without an Illumina sequencing-primer or sample-index recipe in this branch.

## Molecular representation and limits

The source supports a two-ended Cas9-protected target, background degradation,
heat release, dA-tailing and adapter ligation. These states can be represented
without inventing a guide/target sequence or a specific target length. Protein
protection is a source-declared expectation, not a computed prediction of Cas9
residence time, exonuclease processivity or enrichment efficiency. The article
explicitly reports residual off-target molecules; expected target survival must
not be interpreted as perfect purification.

The complete guide-to-reference cut mapping, guide modifications, complete
LSK109 adapter geometry and complete FFPE-repair substrate effects remain outside
this bounded reading. Their omission from a model does not establish non-disclosure.

## Lineage evidence

🟢 The Results overview explicitly takes downstream library construction from the
adapter-ligation stage of the ONT Cas-mediated PCR-free protocol used with nCATS;
Methods also cites that predecessor for flow-cell preparation. This supports a
**component-scoped link** to nCATS, not inheritance of its dephosphorylation-based
enrichment chemistry. The author response acknowledges Negative Enrichment as
conceptually the same protection/depletion strategy, while distinguishing input,
exonucleases, digestion duration and downstream preparation. Its defining original
must be identified and read before curating a more precise relationship.

## Deferred source targets

- The cited Negative Enrichment original and the specific historical LSK109
  protocol/vendor guide, with their own identities and revisions.
- FFPE Repair Mix M6630S protocol cited in Methods; no substitute current revision
  is assumed equivalent.
- Remaining experimental branches, linked material and independent review.

## Follow-up molecular pass (2026-10-28)

The published article overview 81–94 and Methods 198–226 were independently read
for this model pass; the source-boundary reviewer/author attachments above are
retained as prior-pass evidence, not reread as laboratory protocols. S1 Table was
read at `journal.pone.0241253_supp_pone.0241253.s004.xlsx.txt`, complete
Supplementary Table 1 sheet, guide rows and gBlock entry. The full-bundle scraper
was run again; only published source hits were used. The superseded preprint was
not read for active chemistry. Two originals were read in this follow-up.

🟢 C9orf72 guide entries, verbatim as written in S1 Table:

| Name | Guide sequence | Source target position | Strand |
|---|---|---|---|
| c9orf72_for | TAACGTAGAATAGAACCCGA | chr9:27572027 | + |
| c9orf72_rev | GTTCCCTGGGTGTGAGTCAA | chr9:27576071 | - |

These 20-base sequence entries are not complete manufactured sgRNA molecules.
No scaffold, chemical modification, PAM sequence, exact cut coordinate or target
length is inferred from them. The gBlock is an experimental validation substrate;
this model represents the native genomic branch, not that branch.

The local `ProtectedTarget` state records a duplex occupied at both flanking ends
by guide-directed Cas9 in PAM-in geometry. Its constructor enforces that declared
local scope; it does not compute Cas9 affinity, nuclease accessibility, product
yield or an exact footprint. The graph explicitly carries digested background
products to the later bead cleanup. Residual off-target material may remain in
the recovered library; the waste node does not imply perfect specificity.

The native branch graph passes the structural publication contract for its
**represented scope**, while catalogue status remains notes. In particular, a
passing graph does not establish full source review, exact adapter-end chemistry
or quantitative survival. The local preview is a review artifact. Its LSK109
ligation uses `AdapterLigationGeometry.unavailable`, not an inferred exact T:A
junction. No predecessor constructor supplies nCATS dephosphorylation, LFB washes
or other unsupported defaults.


## Source-qualified public preparation, 2026-10-30

The public page declares `published_instance` for the selected source preparation,
with all unassembled molecular states and material fates left visible. A passing
typed publication gate does not establish sequence-exact end products or assay
performance. Source investigation was closed before implementation; no new
predecessor/vendor source or whole recipe was imported.

The published native-genomic branch now explicitly preassembles the source Cas9/guide RNPs before genomic cleavage. Known C9 spacer strings are preserved as partial source components, not full ordered crRNA/tracrRNA polymers. The45-character genomic target display is inferred scale only, not a mapped target or footprint. Source dATP is distinct from Taq. Heat-released/inactivated protein material and background digestion products continue to cleanup rather than disappearing at catalysis. Figure 1 depicts motor-associated adapters. The graph routes the single Methods Adapter Mix directly into ligation and leaves its packaging and occupied junction unresolved. Elution16.6uL, retained15.8uL and derived untransferred0.8uL are explicit. Source loading/priming supplies are preserved. Cas9 protection remains a qualitative source declaration, not computed resistance, purity, specificity or yield.

The source SFB choice is declared from main Methods; unavailable S1Figure is not used to claim superiority over LFB. The exact historical kit recipe/adapter geometry remains a deferred source/model question, not information declared absent.

The current source scope remains two published originals: main PMC8031414 Methods198–226 and original Figure1 PDFp5/captionp6, plus S1Table original workbook C9 rows3–4 (raw ZIP/XML name/spacer/coordinate/strand). The native genomic branch is not the separate997bp gBlock experiment.

Mandatory bundle scrapers ran during the closed read-only preflight. Literal curator
inventory targets were updated without graph enumeration. Research notes and source
checklists retain deferred linked originals; no accepted absence claim or complete
chemistry/source audit is asserted.


## 2026-11-17 — native-DNA step-by-step protection and finishing

🟢 Re-read published PMC8031414 Methods198–226 (repair, guide/PAM design,
RNP preassembly, Cas9 and exonuclease reactions, dA-tailing, historicalLSK109
ligation/cleanup and actual loading), plus original S1Table/C9 spacer-position rows.
Mandatory scraper rerun; superseded preprint hits remain excluded. Two originals
in this bounded pass, not a full missing-information audit.

Nine connected visible molecular steps now show nick-repair rationale, source
C9spacers/PAM-in selection, two-ended Cas9 protection, qualitative exonuclease
survival with background products still present, heat-release, computed3′dA
geometry, actual source adapter/motor supply, cleanup and nativeMinION loading.
The schematicX-width is not a45bp target, mapped genomic interval or protected
footprint. S1Table GRCh38 target-position annotations are shown as source positions,
not calculated Cas9 cut sites or a measured target-fragment length.

Digested background, possible residual off-target DNA and released proteins remain
explicit until cleanup; proteins and nonpolymeric products are annotations, not
DNA strands. HistoricalLSK109 adapter/motor packaging and occupied junctions
remain unassembled. The native branch has no production PCR; no nCATS5′
dephosphorylation or current kit chemistry is imported. The source16.6µl eluate,
15.8µl retained contribution and0.8µl remainder remain separate from loading supplies.

Whole native target sequence/guide-scaffold pairing and quantitative nuclease
survival remain unassembled. The published997bp gBlock and its guide rows are an
available future target for a separately scoped synthetic demonstration, not a
reason to substitute a synthetic sequence for this nativeC9 reference. No newly
confirmed source absence or complete chemistry validation is asserted.

The fallback audit checked the published Methods sections “Adapter ligation” and “Nanopore sequencing” (JATS text lines 220–226) and the adapter depiction in Figure 1. The model now treats loading as physical mixing of the retained eluate and loading supplies. Historical SQK-LSK109 adapter composition and the exact molecular tether association remain open.


## Recovered wash figure and MinION library handoff

The publisher’s S1 Figure compares same-sample SFB and LFB runs of a
4,044-base target, with 9,000 reads plotted per condition. The panels
report read length and mapping quality. The selected diagram follows the
published Methods’ SFB wash. The figure leaves the physical AMX boundaries
and the archive identity of the wash comparison open.
[Published S1 Figure](https://journals.plos.org/plosone/article/file?id=10.1371%2Fjournal.pone.0241253.s001&type=supplementary)

The cited author protocol names AMX and distinguishes mixing the selected
eluate with the loading supplies from loading the primed R9.4.1 flow cell.
The author README identifies MinKNOW v19.05.0 with Guppy flip-flop
basecalling. ENA identifies SRR13294979 and SRR13294978 as the two
C9orf72 single-read MinION replicates within the four-run healthy-donor
project. Figure 3 shows alignments from both genomic strands. Adapter
retention before deposition, the ordered AMX strands and the original
ligation junctions remain open.
[Pinned protocol and README](https://github.com/adw222/CaBagE-manuscript/tree/daea5339e6c0291461c683c8ca9ca616865a5022)
· [ENA study PRJNA687491](https://www.ebi.ac.uk/ena/browser/view/PRJNA687491)
· [Published Figure 3](https://doi.org/10.1371/journal.pone.0241253.g003)

## Repair and bead recovery

The [September 2020 archive of the cited NEB M6630 procedure](https://web.archive.org/web/20200927015409id_/https://international.neb.com/protocols/2015/01/16/protocol-for-use-with-nebnext-ffpe-dna-repair-mix-m6630-and-other-user-supplied-library-construction-reagents)
places an AMPure XP cleanup after nick repair. The authors' pinned CaBagE
protocol gives a different bead ratio and ethanol concentration for that
cleanup. The model carries the recovered repair eluate into target
protection. The chemistry of individual repaired bases remains open.

The pinned CaBagE protocol also dilutes the completed ligation mixture with
IDTE before the post-ligation bead recovery. The open workflow carries the
same adapter-bearing material through that dilution and the published
Short Fragment Buffer washes. [Pinned author protocol](https://github.com/adw222/CaBagE-manuscript/blob/daea5339e6c0291461c683c8ca9ca616865a5022/CaBagE-Protocol.md)

The cited nCATS paper describes an SQK-LSK109 library with Long Fragment
Buffer washes, a different ligase and a different eluate volume. CaBagE
specifies its own corresponding operations. The precise historical AMX stock
and occupied adapter junctions in the healthy-donor library remain open.
[Gilpatrick et al., Cas9 Cleavage and Library Prep](https://pmc.ncbi.nlm.nih.gov/articles/PMC7145730/)

## Representative retained ends (sequencing-ends repair, 2026-12-20)

🟡 The final library now shows three bases at each target end instead of an end-less placeholder. The S1 Table prints the C9 forward spacer (`TAACGTAGAATAGAACCCGA`, + strand, chr9:27572027) and the reverse spacer (`GTTCCCTGGGTGTGAGTCAA`, − strand, chr9:27576071). The study places them in PAM-in geometry. SpCas9 cleaves 3 bp from an NGG PAM, so the retained region begins with `CGA` + `NGG` on the left and ends with `CCN` + `TTG` on the right. The PAM N is a genomic base the source does not print, and a blunt cut is assumed. The dT seam and the 3′ dA tail flank these bases because the study dA-tails before ligation. 🔴 The LSK109 AMX strands are not published in any inspected document, and no current Chemistry Technical Document adapter is assigned to this older kit. They remain in the 5′ label of each drawn strand and are not drawn as bases.

## AMX arm drawn from ONT LSK109 read motifs, 2026-12-20

🟡 The SQK-LSK109 adapter is now drawn as the inferred AMX duplex arm
`{{= cabage.AMX_ARM }}` with a 3′ dT that pairs with the target's dA tail. The
adapter ligation now uses a known cohesive geometry. ONT's
[Dorado 2.1.0 SQK-LSK109 custom-primer example](https://software-docs.nanoporetech.com/dorado/2.1.0/barcoding/custom_primers/)
searches for the front motif `AATGTACTTCGTTCAGTTACGTATTGCT` at read starts and
the rear motif `AGCAATACGTAACTGAACGAAGT` at read ends. The arm is the interval
between the adapter dT and the insert dA (same inference as the Pore-C page).
In a bounded sample of the study's run SRR13294979 (first 10,000 reads, kept
outside the repository), 95 reads start with the arm, then `TTGCT`, then genomic
DNA. Most archived reads appear adapter-trimmed. ONT does not disclose the
motor protein or leader, which stay as the labelled 5′ continuation.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The AMX top strand now starts with the `AATGT` bases of ONT's Dorado SQK-LSK109 front template (`AATGTACTTCGTTCAGTTACGTATTGCT`, class b: Dorado v0.7.0 `AdapterDetector.cpp` l.49 and the Dorado 2.1.0 custom-primer documentation), followed by the 22-nt arm and the 3′ dT; the 22-nt partner strand comes from the rear template. Drawn inferred for the study's R9-era kit (SQK-LSK109). The AATGT bases are drawn unpaired because the partner strand beyond the arm is not published.

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
