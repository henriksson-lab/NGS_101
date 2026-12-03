# Protocol presentation pass — reboot handover

Saved 18 November 2026, 18:52 UTC. Read this before resuming; the older
`HANDOVER-REVIEW.md` concerns a different October review and is not current state.

## User request and delivery

Improve prioritized protocols toward useful, connected molecular step-by-step
pages, using available originals and moving on when source assembly is blocked.
The user requested a ten-hour pass, a parallel CI investigation, and **push when
finished, then ensure the actual GitHub CI run succeeds**. The latest instruction
is to save this handover before a reboot. Stop work here until the user resumes.

The goal service currently reports `blocked`, with 8,904 seconds (about 2h28m)
recorded. Its original ledger deadline, 17 November 10:27 UTC, is stale after the
interruption/retry. Do not claim that ten hours of active work were completed or
that the entire queue is finished. No goal-state change was made for this handover.

## Repository state

Working directory: `/data/henriksson/github/chem`, branch `main`.
HEAD: `561910b0`.

Local checkpoint commits, oldest first, **not pushed during this pass**:

- `440a9ccd` — HydEn-seq, TLA, KAS-seq, Nm-seq.
- `f9afe836` — MethylRAD, NJU-seq, BALI, MOLseq.
- `5a8cb5df` — PCL-seq, CH-ATAC-seq, PHOTON.
- `b9521653` — emRiboSeq, iCLIP, 2OMe-seq.
- `7a1d27f6` — BID-seq, m6ACE-seq, HydraPsiSeq.
- `99695db3` — CaBagE, mNET-seq; non-DNA byproducts drawn as annotations.
- `561910b0` — SNU-Seq; molecular DTT role and conditional QuantSeq walkthrough.

The last known pushed commit before this pass was `ae462cdd` (Spatial VDJ update).
Verify remote state again before the eventual push.

Before writing this handover, exactly four tracked files were modified and
unstaged:

- `catalogue/curation_rounds/2026-11-17-presentation-priority-10h.json`
- `catalogue/source_reviews/nick-seq__10.1093+nar+gkaa473.json`
- `nick-seq__10.1093+nar+gkaa473/01_nick-seq.md`
- `nick-seq__10.1093+nar+gkaa473/tools/chem.py`

These are the completed Nick-seq graphic-reading follow-up and queue triage;
they have not been checkpoint-committed. This handover adds another untracked file.
No CPEC implementation changes have been made.

## Durable work queue and scientific limits

Primary ledger:
`catalogue/curation_rounds/2026-11-17-presentation-priority-10h.json`.
It contains baseline/after presentation measurements, exact inspected source
locations, implementation summaries, checks and deferred boundaries.

Current ledger counts:

- 20 protocols: `implemented_checks_passed`.
- 97: `queued`.
- 4: `deferred_source_boundary` (ARM-seq, TCP-seq, POINT, CATCH-Seq).
- 2: `deferred_existing_molecular_walkthrough` (TF-chRDP, fastGRO).
- 1: `deferred_for_molecular_assembly` (scSPRITE).
- 1: `source_graphics_inspected_further_assembly_deferred` (Nick-seq).

The twenty improved pages are the protocols listed under the seven commits above.
They now expose connected molecular steps and useful source/primer explanations.
**This does not make all twenty chemically complete or gold-certified.** Many
actual occupied library products, historical kit primers and acquired read masks
remain unassembled. Conditional expected end references do not replace unavailable
geometry in the actual preparation graphs. Source review JSON status remains
`in_progress`; no new confirmed-absence outcome was accepted.

Source-related additions and constructor checks worth preserving:

- BALI: source root/index ligation and A0XX primer footprints, separate ROI
  populations, source feature identity and conditional final duplex.
- MOLseq: local 21/42 splint interfaces, source letter identity retained across
  pieces, conditional LD/enrichment primer references; full ROI schedule unresolved.
- PCL-seq: symmetric ISPCR and P7xx/S5xx references retain source extra AG in
  ME-long, inline code, UMI and both indexes; PCR does not copy biotin chemistry.
- CH-ATAC: computed three-strand HY capture versus separate free-HY blocker
  class; conditional filled-end PCR references, source discrepancies retained.
- PHOTON: dual uncaging, original internal biotin versus DNA copying,
  conditional WTA footprints, DASH fragments before actual cleanup.
- emRiboSeq: RNA nick/end classes, noncovalent biotin splint, template dd-block
  versus copied DNA; primer A binds 26 bases and copies the remaining four.
- iCLIP: original replicate-1 nonterminal RT landing, circle closure, local
  BamHI helper (23-nt core plus unpaired AAAA), conditional designed-site
  reopening and 20/19-nt PCR footprints. Additional unknown RNA BamHI sites
  remain an explicit limit. Actual graph PCR geometry remains unavailable.
- BID-seq: RNA adduct remains present when a complementary cDNA base is omitted;
  both random windows and inline code survive conditional copied cores.
- m6ACE: protected RNA A is retained, soluble degradation products precede
  physical washes, later spike does not inherit prior bulk PNK. Terminal ddC
  is a copied template base, unlike a non-nucleotide C3 spacer.
- mNET: ATP corrected to a molecular structural donor; source post-MNase RNA
  5′OH-to-5′P change is explicit; phosphatase-minus PNK precedes extraction.
- SNU: DTT corrected to a molecular reducing reagent; source five-minute
  elution interval is separate condition data. FWD continuation and Ion endpoint
  remain conditional dated-guide references, not an experimentally verified split.

## Uncommitted Nick-seq follow-up

Earlier attempts could not render the original supplementary DOCX. This time
LibreOffice succeeded outside the restricted runtime. All three rendered pages
were inspected: Figures S1/S2 are motif/context/result plots; Table S1 is mapped
read statistics. Page 3 points to separate locus-result spreadsheets.

The public caveat no longer falsely says these graphics remain unread. The note
and source review record the actual inspection. Historical SMART ChIP-seq kit
polymers remain unassembled; this is **not** an oligo-absence conclusion. The
existing NT/TdT molecular walkthrough and actual graph were unchanged.

Original:
`/husky/henriksson/NGS101_papers/sources/nick-seq__10.1093+nar+gkaa473/nar_gkaa473_supp_gkaa473_supplemental_files_Cao_et_al_Supporting_Information_2020_4-25.docx`

Temporary inspection artifacts (may disappear on reboot):

- `/tmp/nar_gkaa473_supp_gkaa473_supplemental_files_Cao_et_al_Supporting_Information_2020_4-25.pdf`
- `/tmp/20261117-nick-supp-1.png`, `-2.png`
- `/tmp/20261117-nick-s1table.png` (page 3, workbook pointers)
- `/tmp/20261117-nick-convert.log`, `20261117-nick-oligos.log`

Reproduce with LibreOffice headless DOCX-to-PDF conversion into `/tmp`, using a
temporary user profile, then `pdftoppm`. Do not commit the source or its images.
Build, pairing lint and source-review schema check passed; notes were rebuilt.

## Most recent unfinished investigation: CPEC

This has **no repository edits yet**. The source supplement is available and
more informative than the old generic page/note suggests:

`/husky/henriksson/NGS101_papers/sources/cpec__10.1371+journal.pone.0006441/journal.pone.0006441_supp_pone.0006441.s001.doc.txt`

Read main Results/Figure 1A and the supplement's preparation/primer table and
construct inventory. The supplement contains complete primer orders, published
PCR-product sizes, and circular construct sequences (including the 2644-bp
pSOS-LacZhis6 reference). The old page only shows generic prepared fragment roles.
Scraper was run: `/tmp/20261117-cpec-oligos.log`.

Potential next work: inspect the original DOC layout/overlap annotations, then
derive a source-qualified concrete overlap/primer example if supported. The
printed SOSH6-L/R and LacZH-L/R entries have identical pairs in the text
extraction. Their orientation/template interpretation has not been resolved.
**Do not publish an error claim or invent a repaired primer pair.** Full primer
lengths are not automatically overlap lengths; arithmetic on the stated fragment
and plasmid sizes alone does not establish a discrepancy. No source-qualified
PCR/assembly reconstruction has yet been accepted. Keep the investigation capped
and move on if the mapping cannot be justified promptly.

## Validation already completed

Each edited protocol passed its focused suite, page build and pairing lint.
Relevant original-oligo guards and source-review JSON checks passed; existing
documented parser exemptions (for example appended ddC/adapter row formatting)
were retained, not bypassed. `build_docs.py --check` reported all 1657 notes current
at the last checkpoint; Nick-seq notes were rebuilt subsequently.

Parallel CI worker `/root/fix_ci_20261117` made no changes and reported these
shared checks passing locally:

- Renderer/docs 2273; source tools 227; sequence catalogue 57.
- Annealing 47; nucleotide simulator 10; presentation audit 31.
- Samplesheet catalogue 1044 source + 480 kit trials, zero failures.
- All six JavaScript/UI suites and 24 public-alignment checks.

An intermediate `build_site.py --no-checks` snapshot passed: 599/599 diagrams,
505 published schematics, 468 documented NGS graph contracts, all relative links
resolved. It predates later edits and **is not final validation**. Log:
`/tmp/20261117-midpass-site.log` (ephemeral).

Latest remote CI checked before these commits was successful for `ae462cdd`:
https://github.com/henriksson-lab/NGS_101/actions/runs/43967521610
This is **not** CI validation of the new local commits.

## Resume and delivery

1. Read current `AGENTS.md` and `DESIGN.md`, inspect `git status`, then this ledger.
2. Preserve/commit the validated Nick-seq follow-up and queue triage as appropriate.
3. Continue the authorized source-supported pass using the priority tool. Some
   high-scoring pages already have honest molecular-class walkthroughs but lack
   historical whole kit polymers; do not manufacture sequences or add diagrams
   merely to reduce the heuristic score. Every deferral needs its concrete scope.
4. On completion, run appropriate changed-protocol checks, source/schema guards,
   docs freshness and a **full current site/relative-link build**. The ATP and DTT
   role changes and both local renderers already have focused regressions.
5. Commit, push, inspect the GitHub Actions run for the pushed SHA, fix any actual
   failure and verify success. The user explicitly authorized this; no further
   confirmation is needed. Do not claim the goal complete merely on a checkpoint.

Useful audit:

```sh
python3 tools/audit_protocol_presentation.py --exclude-source-blocked --built-only --limit 35
python3 tools/audit_protocol_sources.py --check <protocol-dir>
python3 tools/selftest_source_oligos.py <protocol-dir>
python3 tools/lint_pairing.py <protocol-page.html>
python3 build_docs.py --check
python3 build_site.py
```

Git writes need sandbox escalation because `.git` is read-only in the default
sandbox. SSH pushing previously failed; this authenticated HTTPS form worked:

```sh
git -c credential.helper= -c 'credential.helper=!gh auth git-credential' push https://github.com/henriksson-lab/NGS_101.git main
```

Sources remain external under `/husky/henriksson/NGS101_papers/sources/`.
Read original text/graphics, run the primer scraper, follow the 10-minute /
three-original capped review, and preserve published-version/source boundaries.
No source files, generated HTML, `_site`, runtime binaries or model attribution
belong in commits. Do not assume the old subagents survive the reboot.
