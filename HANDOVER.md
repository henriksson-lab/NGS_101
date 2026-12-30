# Handover — state on 2026-12-30

This note covers the disabled-protocol repair work from 2026-12-19 to 2026-12-23. It records where the work stopped, the open decisions and how to resume. Rules and their rationale stay in `AGENTS.md` and `DESIGN.md`. User decisions with dates are logged in `catalogue/manual_protocol_reviews.md`.

## Where things stand

| | Count |
|---|---|
| Catalogue entries (`catalogue/ours.tsv`) | 840 |
| Documented (switched on) | 619 |
| Construct-building pages / assay pages | 33 / 4 |
| Disabled | 184 |
| Finished schematics on the site (last build) | 643 |

- The last pushed commit is `260f518a4`. Its build passed: every link resolves, and the same 12 documented pages are left out by site checks as before. They are artic, catch-nanopore, ch-atac, cropseq-multi, dnbseq, invadeseq, ovation, isoseq, kinnex, raisin, sccat and stlfr; each fails the library-ends or repeat-boundary gate shown in the build log.
- `catalogue/published_discrepancies.md` is the central register of published errors. It is regenerated with `python3 tools/published_discrepancies.py`; extra rows go in `catalogue/published_discrepancies_extra.tsv`.

## Open questions for the user

1. **Silent-CPTM** (`silent-cptm-phage-encoding__10.1021+jacs.5b10390`). The page is built and passes every gate, but it is still disabled. Its SI says the steps were "adapted from" Ng et al. 2015 (two papers: Methods Mol Biol and JACS) and Matochko et al. 2012. They are unread and marked not relevant, because the SI prints every oligo, enzyme and primer drawn. Decide: enable as is, or download those papers first.
2. **DNA Typewriter** (`dna-typewriter__10.1038+s41586-022-04922-8`). It passes every gate but is held as a possible scope cut. The main bulk Illumina route (Figs 1–3) is drawn in full. Four parts are left out, with reasons:
   - recorder construction and editing in living cells;
   - the bulk UMI route, whose UMI primer is not printed;
   - the PacBio long-amplicon route, whose indexed primers are not printed;
   - the single-cell Fig. 4 route.

   Decide whether this is acceptable.
3. **PIP-seq** (`pip-seq__10.1038+s41587-023-01685-z`): the capture-tail donor junction. Read checks are written up in the notes, section "Read evidence on the capture-tail junction (2026-12-22)". In the 2020, 2021 and commercial bead lots, the last 8-nt barcode block is followed directly by the N12 UMI and poly(T), with no constant donor bases. The paper does not say which experiments used prototype beads, and no lot matches the Methods' "four barcodes". Decide: redraw the end as observed (linker, barcode, UMI and poly(T), with the ligation point open and scoped to the 2020–2021 runs), or keep the placeholder.
4. **Sign-offs on protocols already enabled, where the agent made a judgement call:**
   - **Perturb-DBiT:** the direct-capture sgRNA branch is not modelled; its oligos are listed in a closed section.
   - **CAT-ATAC:** standard 10x Multiome parts are imported from the still-disabled Multiome module, which the user rejected on 2026-12-13.
   - **Stapleton synthetic long reads:** the default route is now genomic DNA instead of HCT116 mRNA. Reads partly disagree with the derived circle junction; that disagreement is shown as an observation.
   - **RiboLace:** the full RT primer is inferred from Ingolia 2012.
   - **Rend-seq:** the P5-side primer is inferred.
   - **ProximID:** the capture primer is inferred from the CEL-Seq2 family.
   - **TAB-seq:** the ligation view is cluttered.
   - **CAP-seq (RNA proximity):** the open workflow has 17 steps.
   - **CHART-seq:** the library is drawn as the standard paired-end route, although GEO calls it "modified".
   - **m6A-SEAL:** follows the article's non-directional kit, where GEO names the Directional kit.
   - **MSCC:** the adapters come from the authors' patent example.
   - **Apt-seq:** the aptamer read route is shown as two candidates.
   - **FOODIE:** the bulk adapters are inferred as Nextera.
   - **ESEGA:** the converted core is inferred.
5. **Other open items from earlier sessions:**
   - Bind-n-Seq flanks as inferred legacy Illumina chemistry.
   - The unread DREAM supplement, which appears non-procedural.
   - Whether the author-manuscript rule also covers supplements (NICHE-seq).
   - Rework of the 10x Multiome page.
   - A TruSeq-style inference for Duplex-Repair.
   - The Pu-seq companion protocol used as the kit source.
   - RIMS-seq, fixed 2026-12-22: P5 + TruSeq Read 1 had duplicated ACAC. PEM-seq keeps the duplication on purpose, because its printed primer has it.

## Disabled protocols, by blocker (approximate, from the source reviews)

- **Waiting for a downloaded paper or supplement:** most of the 184. The list is `catalogue/needed_downloads.txt`. Drop the files in a folder; each is filed as `user_<name>` with a MANIFEST row, then `tools/doctext.py` is run and the protocol is re-reviewed.
- **Chemistry never published or undisclosed** (a paper download won't help; reads or an approved inference might):
  - SHARC-exo: the barcode end was trimmed off the deposited reads.
  - NGGM: no primers printed and no reads found.
  - LINNAEUS: the reads confirm the v1 bead, but the published reverse primer conflicts with it.
  - LoopSeq: proprietary.
  - ScarTrace: three nested-PCR primers are unprinted.
  - SAMOSA: the PacBio barcoded-adapter layout is unknown.
  - NSCR: no IntegenX PrepX adapter sequences.
  - AHARIBO and Ribo-ITP: proprietary kit oligos; the Diagenode guide returns 404.
  - Poly(A)-seq Yu2020: proprietary oligos.
  - Duplex-Repair: undisclosed IDT adapters.
- **Also needing a paper:**
  - MapR: reads show only 11 adapter bases, and the Cell Reports version is missing.
  - m1A-MAP: the Mol Cell version.
  - SLIC-CAGE: the Murata 2014 chapter.
  - Sprox-seq: published Tables S3/S9.
  - Peptide reverse translation: the published full text.
  - TRIBE: Khodor 2011 and the Pennington SI Table S3; its main route also still needs drawing.

## How the work was run (to resume)

- Agent briefs are in `plans/curation_briefs/`. `disabled_brief2.md` is the base brief; the others add round-specific rules and refer to it by file name. Each batch got 3–4 protocols; agents reported READY or HELD, and only the main session enabled protocols.
- **To enable a READY protocol:**
  1. Set its profile in `catalogue/properties.tsv`, replacing `pending_source_review` with e.g. `illumina_dna` or `illumina_rna`. Replace `availability=not yet curated` with real facets.
  2. Run `python3 tools/enable_protocols.py <dir> ...`.
  3. Run `python3 catalogue/tools/selftest.py`; it must print "all 86 checks passed".
- **Before pushing:** run `python3 tools/published_discrepancies.py`, `python3 tools/selftest_sources.py` (241 checks), `python3 build_docs.py` and `python3 build_site.py`, one at a time.
- **Pushing:** SSH keys were not available in the agent session. Pushes went over HTTPS with the `gh` login: `git -c credential.helper='!gh auth git-credential' push https://github.com/henriksson-lab/NGS_101.git main`.
- **Read checks:** bounded samples of at most 20,000 spots (`fastq-dump -X`) with download scripts and manifests, stored in `/husky/temp/<protocol>_reads/`. Outcomes are in each protocol's notes ("Read check" sections) and in its source-review `bounded_checks`.
- **Standing constraints:**
  - Low RAM: at most about 6 agents at once, and one `build_site.py` at a time.
  - Do not clear fetcher rate-limit markers.
  - Never commit papers or reads.
  - No LLM attribution in commits.
  - When Opus safeguards stop an agent, rerun the batch on Sonnet.
