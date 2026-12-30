# AGENTS.md

Instructions for coding agents working in this repository.

Base-by-base documentation of NGS library chemistries (what the DNA construct looks like at
every protocol step), in the style of Teichlab's scg_lib_structs. `README.md` is the
short reader-facing introduction. `MAINTAINERS.md` holds the detailed build and handover
guide; this file is the condensed working guide for coding agents of any kind.
`CLAUDE.md` only imports it, so edit this file, not that one.

`HANDOVER.md` records the current state of the disabled-protocol work, open questions for the user and how to resume; `catalogue/needed_downloads.txt` is the list of papers still to be downloaded.

Project policy and its rationale live in `DESIGN.md`. Read it before changing site
presentation, protocol boundaries, evidence display, or model/test responsibilities.

## Commands

The chemistry library and website build use the Python 3 standard library, without
third-party dependencies (that is why `lib/mdrender.py` is a home-grown Markdown
renderer). The animation authoring and video-export tools are exempt, as approved
2026-10-31: use suitable third-party libraries and external tools, including FFmpeg,
for native offline rendering and MP4 export. Document their installation requirements
separately; ordinary chemistry tests and website builds must not require them. Do not
check in runtime binaries or generated videos.

Approved browser-only exception (2026-10-21): the Anneal primers tab may load pinned
Pyodide 314.0.7 on demand to run the existing Python model in a Web Worker. Keep the
Python/site build offline and standard-library-only; this browser exception does not
authorize Python packages, npm packages or a Rust toolchain for annealing. The separate
animation exception above still applies. Runtime binaries are not checked in. See
[plans/annealing.md](plans/annealing.md).

```sh
# self-tests: shared primitives once, then only protocol suites affected by an edit
for t in */tools/selftest.py */*/tools/selftest.py; do python3 "$t"; done
python3 tools/protocol.py test fisseq__10.1126+science.1250212  # wrapper-free protocol
python3 tools/protocol.py audit fisseq__10.1126+science.1250212 # graph, visible sequence and pairing
python3 small-seq__10.1038+nbt.3701/tools/selftest.py   # a single protocol's suite
python3 tools/selftest.py          # Markdown renderer, computed facts, docs build
python3 tools/selftest_sources.py  # source fetcher: DOI routing, download validation, fetchers (offline)
python3 tools/selftest_source_oligos.py [protocol-dir ...]  # local source-text transcription guard
python3 tools/audit_pcr_primers.py [protocol-dir ...]  # PCR primer assignment and coverage audit
python3 tools/check_chemistry.py --details  # scoped molecular claims across ten pilots + five boundary examples
python3 tools/lint_pairing.py [page.html ...]   # drawn duplex columns must base-pair

# build
for b in */tools/build_page.py; do python3 "$b"; done   # protocol diagram pages
python3 tools/protocol.py build fisseq__10.1126+science.1250212  # wrapper-free page
python3 build_docs.py              # every .md -> sibling .html + notes.html (only changed)
python3 build_docs.py --check      # exit 1 if any note page is stale; --force, --list
python3 build_index.py             # index.html (runs the self-tests to get check counts)
python3 build_site.py              # all of the above + _site/ (the website), link-checked
python3 -m http.server -d _site    # preview; CI deploys it (.github/workflows/pages.yml)
```

Citation counts are a checked-in OpenAlex snapshot, not a network build dependency. Run
`python3 tools/fetch_citations.py` whenever a protocol with a defining DOI is added or
removed (and whenever a deliberate refresh is requested; optional `OPENALEX_API_KEY`).
The index loader requires one snapshot row per defining DOI, including unresolved rows,
while normal builds remain offline.

There is no test framework: a selftest is a script using `checks.Check` (`check(label, got,
want)`), prints PASS/FAIL/SKIP and exits 1 on failure. To run one check, run its suite.
For a wrapper-free private preview, also run `tools/protocol.py audit <protocol-dir>`.
Compare its graph findings and rendered gates with the review ledger before
committing. A passing native self-test alone does not detect added publication holds.

## Reading sources: the source tools

All articles, supplements and text conversions live in
`/husky/henriksson/NGS101_papers/sources/<slug>/`. This is the default in
`lib/storage.py`; `CHEM_DATA` explicitly overrides the storage root. Read and write
there directly. Do not recreate local copies or compatibility links in the checkout.
Older scattered references were moved under that root's `legacy/`, preserving
their former repository-relative paths. Use `storage.data_root()`,
`storage.sources_root()` and `storage.legacy_reference()` in Python readers.
For the shell examples below, set `CHEM_DATA` explicitly:

```sh
export CHEM_DATA=/husky/henriksson/NGS101_papers
```

Three standard-library CLIs in `tools/` for turning a paper into reference notes. Every
one has a full `--help`; this is when to use which. Their output is a **pointer into a
document, never a fact** — verify against the source text before anything goes into a
note or a protocol module, and mark it 🟢 only once you have read it there.

| Tool | Does | Typical call |
|---|---|---|
| `tools/get_sources.py` | Fetches everything legitimately reachable for a protocol in the catalogue (or a DOI): the upstream scg_lib_structs page (inspiration only, never a source — see below), PMC full text, the **PMC Cloud** bucket (JATS XML, PDF and supplements — also of author manuscripts whose PMC download page is gated), bioRxiv PDF + supplements, Nature-family supplements from Springer; links preprints and published versions both ways; then runs every special-case **fetcher** (below). Into `$CHEM_DATA/sources/<slug>/` with a `MANIFEST.tsv`. Every download is validated by type (a PDF must be a PDF, an XLSX a whole zip, an article page not a challenge page); a failed or invalid one becomes a `(manual)` row with its URL and reason. Skips what is on disk and valid. | `python3 tools/get_sources.py "sci-CAR-seq"` · `--slugs a,b` · `--doi 10.1101/829960` · `--todo` · `--all-ours` · `--revalidate` · `--list` · `--fetchers` |
| `tools/doctext.py` | PDF / DOCX / XLSX / HTML → a plain-text twin `FILE.txt` beside the original (XLSX as tab-separated rows under `## sheet <name>`). EPS figures are converted when Ghostscript is installed; unavailable conversion tools skip that file. `get_sources.py` runs it on everything it fetches. **Read and cite the `.txt`**: line numbers from the other tools point into it. Inspect original figures when layout or graphical marks matter. | `python3 tools/doctext.py DIR` · `FILE --stdout` |
| `tools/scrape_primers.py` | Lists every oligo-like sequence: the bases (PDF line-wrap rejoined; shorthand like `T30VN` and placeholders like `[8-bp barcode]` kept inside the oligo), the oligo **as written with its modifications** (`/5Phos/`, `rApp`, `-ddC`, `rGrG+G`, `*`, RNA `rN` or U), the parsed modifications, a nearby name, the `lib/` sequences it contains on either strand, other lines with the same oligo, and context. Tuned for **recall**: expect false hits. A family of table rows differing only in an index/barcode window is collapsed into one hit; files are ordered by their most oligo-like hit; `--max-hits` cuts the lowest scorers. `--find` treats N, U and IUPAC letters as base classes and sees through modifications and placeholders. | `python3 tools/scrape_primers.py $CHEM_DATA/sources/<slug>/` · `--tsv` · `--all` · `--known-only` · `--find SEQ` (either strand; `--strict` for letter-equal) |

**Special sources are fetchers, not hand downloads.** A source the generic routes miss
(a vendor user guide, a GitHub repository, protocols.io, a publisher API) gets either a
row in `catalogue/extra_sources.tsv` (slug, source, what, why — `source` is a URL or
`handler:arg`, e.g. `scg:data/BD/*`, `protocolsio:<doi>`, `doi:<doi>`, `pmccloud:<PMCID>`
or `pdf:<URL>` for an identified PDF whose URL lacks a PDF suffix)
or, for a new kind of source, a module in `tools/fetchers/` (how-to in
`tools/fetchers/__init__.py`; `--fetchers` lists them). For 10x Genomics and BD the
scg_lib_structs GitHub repo (`scg:` handler) mirrors the vendor guides, oligo tables and
barcode whitelists; it is fetched automatically for every protocol upstream has drawn.
Offline checks for all of this: `python3 tools/selftest_sources.py`.

A cached filename is not source identity. The fetcher refuses to reuse or overwrite
a manifest entry assigned to another URL; fix the filename mapping or declare a
distinct original, rather than bypassing that check. In particular, GEO accession
and record scope belong in filenames for its shared `acc.cgi` endpoint. Check the
manifest URL and original accession before counting a cached document as read.

The protocols.io fetcher follows attachment links in both the PDF and the public
metadata for the PDF's printed protocol integer ID. Legacy XLS order sheets may be
linked only in that metadata. A PDF with no attachment annotation is therefore not
evidence that the named workbook is inaccessible; do not substitute a newer protocol
revision without checking its identity.

**Interactive browser downloads are permitted (user authorization, 2026-10-30).**
When standard fetchers cannot retrieve an article or supplement, use an interactive
browser to follow publisher links, complete ordinary browser verification checks and
download through access available to the user. This includes ordinary interactive
verification on publisher sites. Browser-fingerprint spoofing, headless challenge
solving and proxy rotation remain outside this permission.

Save browser downloads in the same external source directory, record the exact original
URL and source identity/version in `MANIFEST.tsv`, and run `--revalidate` before using
them. If interactive access still fails, retain the actual URL for manual retrieval.
Papers and supplements must remain outside the checkout.

Automated fetcher throttling and host cool-downs remain in place; do not clear or disable
their markers to retry the same automated route.
`tools/fetchers/base.py` spaces requests per host across all fetcher processes (8 s for
publishers) and stops requesting a host for six hours once it serves a challenge or HTTP 429;
the cool-down markers are under `$CHEM_DATA/sources/.cache/ratelimit/`. The scraper
finds oligos, not reaction order: the methods still have to be **read**.

**Source revisions are part of identity.** Preserve a cited revision in retrieval
URLs and cache names. Check the returned original's printed revision and exported
identity before treating it as that source. A current export cannot stand in for
an earlier cited revision; matching selected components does not prove complete
revision equivalence. Rejected responses stay outside ordinary source reading.

**Published version first.** If a paper is published, use that article and its
published supplements; normally disregard its preprint and preprint supplements.
Do not merge versions or treat an ordinary revision change as a published error
or unresolved source conflict. A preprint may supply a specific necessary detail
omitted from the publication only with an explicit reason, verified applicability
and a provenance/uncertainty label; it never overrides a published value. Keep
historical audits as history, not current authority. For an excluded superseded
preprint, independent absence-audit readers check its identity and supersession;
they need not re-read its chemistry. See DESIGN.md.

**Capped breadth-first curation.** Work from the selected round ledger in
`catalogue/curation_rounds/`. Inspect defining originals and chemistry supplements
across the batch before following links. Investigation is limited to 10 minutes
and three originals per protocol; leave justified edits consistent and verified,
then move on. Record inspected sections and actual deferred targets. Do not
recursively chase references, build fetchers or expand into an architecture
migration. Later follow-up rounds stop at directly linked originals, depth one.
A completed capped pass is not a complete protocol review. The missing-information
gate below remains unchanged.
Record a deferred original as unread. Use unavailable when a verified access or
retrieval failure blocks inspection.

**Follow delegated methods to their originals.** When a defining source directs the
reader to another paper, supplement, detailed protocol, or kit manual for a step,
include the relevant sections of that original in the protocol's source review.
Check the cited version, the specific material or reaction it supplies, and every
local exception before using its details. Record the locator, revision, sections
checked, applicability, and disposition in the round ledger or source-review
record. If the delegate itself points elsewhere for a necessary specification,
record that dependency and review it in a follow-up round. The per-round source
cap controls scheduling. A relevant original that remains unread or inaccessible
leaves the affected step open and blocks closing the protocol audit. A finished
schematic must cover all procedural sources it relies on for the route shown.
Citations supplied for background or attribution do not establish procedural
inheritance; record the reason if a cited source is outside the procedural scope.

**Review cited NGS methods before analyzing public reads.** Before sampling
or analyzing a public sequencing deposit, complete and record the review of
the original papers and other procedural sources that the defining article or
its supplements cite for the library preparation or sequencing method in
question. A relevant citation that remains unread or inaccessible blocks read
analysis for that preparation. Once those sources have been checked, look for
a matching public sequencing deposit if an adapter, primer, index, or junction
relevant to the schematic remains unresolved.
Check sample identity, read layout, and any trimming before sampling. If
suitable reads are available, make a bounded attempt to find reproducible
sequence evidence and record the accession, read subset, method, and result.
Record the concrete blocker when matching reads are unavailable, inaccessible,
or unsuitable. A recurring read motif can support a sequenced interval; assign
a complete oligo or physical junction only when the evidence establishes it.
Keep downloaded reads and derived data outside the repository.

**Standard vendor chemistry does not need an exact manual revision (user decision,
2026-12-20).** Illumina adapters and primers, SMRTbell hairpins and sequencing primers,
Nextera and similar widely documented components may be drawn from any authoritative
vendor document or established reference, marked inferred, with the study's kit named.
Request an exact revision only when the study modifies the chemistry or the revisions
are known to differ in a way that changes the drawing. Do not queue period manuals
whose URLs return 404 for this purpose.

**Check PubMed Central before calling a paper blocked.** Look the DOI up in PMC and
Europe PMC (author manuscripts often include supplements) and fetch it with a
`pmccloud:` row before adding a manual download request.

**Use evidence-supported inference to fill gaps.** Show an inferred sequence,
structure, or reaction when reviewed evidence supports it for the selected
preparation. State the supporting sources, reasoning, and remaining uncertainty
in the protocol notes, and mark the affected diagram as inferred. If multiple
models fit, show their shared interval or clearly labelled candidate views.
A compatible kit, similar method, or positive local pairing alone cannot
assign a study-specific oligo, product, or junction.
Before leaving an adapter unresolved, check the defining source, its
supplements, the cited method version and any identified vendor oligo
documentation. Show supported arms and contacts, including scoped inferences.
Record which part of the adapter is still open and what source or read evidence
would resolve it.

Prefer matching raw reads when they could distinguish the candidates. Follow
the cited-method review and bounded sampling rule above. Keep the observed
read sequence distinct from the inference about its physical origin. Use
source-backed inference when raw reads cannot resolve the question, and give
the specific reason in the notes. Inference is allowed in a publishable
workflow when the inferred claim is scoped and the workflow satisfies the
normal publication gates. Preserve a placeholder when the evidence leaves
the depicted bases or chemistry open.

**Missing-information audit gate.** Do not call a protocol's missing sequence,
reagent, reaction detail, or read layout confirmed absent merely because a source
bundle or scraper returned no hit. Keep a checklist of the defining article,
supplements, detailed protocols, cited predecessor methods, vendor documents, and
other chemistry-relevant material linked by those sources. Record each source's
locator, availability, exact sections inspected, and whether linked information was
followed or why it was inaccessible or irrelevant. Two independent readers must
check the original sources and linked material, including any source judged
irrelevant, before a missing-information claim is accepted; an unavailable
relevant source leaves the claim blocked, not confirmed.
Record the two passes and their source checklist in `catalogue/source_reviews/`.
The existing oligo audit ledgers are historical work queues, not evidence of this
two-pass gate by themselves. Show the source checklist and linked-information
disposition on a public page when that page asserts confirmed missing information.

Each checklist row must identify an original document, repository or file. Keep a
desired component specification or an unassigned study-specific value as an open
question; do not invent an unavailable disclosure document for it. A genuinely cited
source with unresolved identity still blocks the associated absence claim. This
distinction does not waive source checks or establish that information is absent.

## Writing up a protocol (notes first)

1. `python3 tools/get_sources.py "<protocol>"` — fetch; check the manifest for `(manual)`.
2. **Always run** `python3 tools/scrape_primers.py $CHEM_DATA/sources/<slug>/`
   when reading an article for a protocol, including its extracted supplements. Review
   the hits and modifications before deciding that an oligo sequence is unavailable.
   Use `--find` for a suspected sequence and `--all` to inspect collapsed primer
   families. The scraper is an aid to reading, never page content or evidence by
   itself: follow its source-line pointers and verify each relevant hit in the
   original article or supplement before using that source fact in notes or a page.
   If the article points to a sequence table but its `.txt` contains only a caption
   or no bases, inspect the rendered original. Image-based oligo tables can produce
   zero scraper hits; an empty extraction is not an inspected table.
3. Read the methods in the `.txt` files. **`upstream_*.html.txt` is not a source.** The
   scg_lib_structs drawn page is inspiration — useful for orienting yourself in a
   chemistry, never evidence: do not cite it, do not take a sequence from it, and do not
   treat agreement with it as verification. Every base and every reaction comes from the
   paper, its supplements, or a vendor document. **A filename prefix is not provenance.**
   Publisher supplements and vendor guides *mirrored* in that repository are ordinary
   originals, but `scg_docs_*.md` is the drawn page's own markdown and `scg_adapters_*.fa`
   is scg's self-authored FASTA — upstream content under an `scg_` name — while a genuine
   vendor PDF can land as `upstream_*` when the page links it directly (the 10x CG00026
   guide is on disk under both prefixes with one md5). The `what` column of `MANIFEST.tsv`
   is the authority. `tools/source_oligo_check.py` excludes `upstream_*`, `scg_docs_*` and
   `scg_adapters_*`; a vendor original that landed under `upstream_*` is therefore invisible
   to that guard, and should be re-fetched through the `scg:` handler so it lands as `scg_*`.
4. Write `<slug>/01_<name>.md` (`<slug>` is the `slug` column of
   `catalogue/scg_lib_structs.tsv`): citation, sources read, what is new, oligos
   **verbatim with modifications**, how they interlock (compute with `lib/`, do not
   eyeball), step by step, final library, read layout, open questions. Example:
   `astar-seq__10.1101+829960/01_astar-seq.md`.
   Curate method-development or component-adaptation links alongside the notes in
   `catalogue/protocol_lineage.json` (see MAINTAINERS.md, "Protocol relationships").
   Multiple parents are allowed. Record inspected evidence, scope and limits, and
   distinguish documented ancestry from design-based inference. Shared primers
   suggest links to investigate; computed similarity never establishes ancestry
   or authorizes inheriting chemistry. Record ancestry-review outcomes in
   `catalogue/protocol_ancestry_reviews.json`: external predecessors, actual original-source
   blockers, or inability to assign formally. Assess a likely earlier design when formal
   attribution is unavailable; use `inferred` for reasoned likely derivation and `guessed`
   for a weaker earlier chemistry analogue, with evidence, scope and chronology. Do not
   force a candidate when none is defensible. Use `tools/audit_protocol_ancestry.py` and
   `tools/suggest_protocol_ancestors.py` to identify unfinished review and candidates.
5. Add the directory to `catalogue/ours.tsv` with status `notes`, `section` `published`
   (or `wip` for our own unpublished work; the catalogue self-test pins the wip set, so
   update its `WIP` too) and `modality` `DNA` / `RNA` / `multi`. Re-run
   `python3 catalogue/tools/fetch_scg_lib_structs.py` (cheap: reuses resolved papers),
   `python3 build_docs.py`, and the self-tests. The entry and notes remain maintainer-facing until its schematic passes publication checks. A `tools/` module, self-test and
   finished schematic page (status `draft` → `documented`) come later; only then does its
   title link to a public page — see MAINTAINERS.md "Adding a protocol".

## Architecture

- **`lib/`** — shared, protocol-agnostic model. `chemdraw.py` (Segment / Construct / Scene,
  complement/revcomp, Tm), canonical sequences in `illumina.py` and `nextera.py`, chemistry
  helpers (`rt.py`, `padlock.py`, `crispr.py`, `plasmid.py`), `seqprimers.py` (locates
  Read 1/2 + index primers on a library by computation), `mdfacts.py` + `mdrender.py`
  (Markdown with computed facts), `page.py` (shared HTML/CSS), `checks.py` (harness +
  `run_common`, retained for legacy suites; new protocol suites do not repeat it).
  Directory placement does not make a helper neutral. The completed ownership
  migrations are recorded in `catalogue/chemistry_decoupling.tsv`; do not reintroduce
  retired source-selecting recipes. A readout label check is not reaction validation;
  distinguish the chemical product from the base reported by sequencing.
- **`protocol_families/`** — remaining shared Chromium partition helper. Legacy
  family recipes were migrated to their protocol owners and retired (see
  `catalogue/chemistry_decoupling.md`). A family name or matching endpoint
  does not establish shared chemistry. Shared operations must receive the molecular
  inputs, reagents, geometry and outputs explicitly; they must not supply biological
  defaults or source conclusions. Protocol modules assemble their own graphs.
  Sharing an operation does not establish equal substrates, ends, conditions or
  products. Keep those choices source-qualified locally; derive comparisons from
  declarations without using apparent similarity to fill gaps in either protocol.
  A pure function with explicit parameters can still encode a biological assumption.
  Keep expected products, off-products and physical versus computational fates local;
  shared checks establish only their stated molecular relation. Unknown values are
  not evidence that two protocols agree.
- **`<protocol>__<doi with / → +>/`** — one directory per protocol, named for its defining
  paper. `catalogue/ours.tsv` is the single record mapping protocol → directory, and the
  catalogue self-test rebuilds directory names from it (so renames must go through it).
  Each contains `0*.md` notes, `ref/` (with `MANIFEST.md`), and `tools/`. Most have
  `<chem>.py`, `build_page.py`, and `selftest.py`; a wrapper-free protocol instead has
  one module declaring `PAGE_FILE`, `protocol_graph()`, `render_page()`, and `selftest()`.
  `tools/protocol.py` builds or tests it, and `build_site.py` discovers it automatically.
  Keep that protocol's citations, displayed oligos, read layout and evidence notices in
  its module. Import a predecessor molecular constructor only when local evidence
  establishes inheritance of that specific component and version; record that scope
  beside the import/use. Similar names or matching sequences alone do not establish it.
  Status `notes` directories hold reference notes only. Scripts bootstrap
  `sys.path` with `HERE` and `HERE.parents[1] / "lib"` (see MAINTAINERS.md "Adding a protocol").
  Construct-building pages use status `construct` and an explicit
  `ProtocolGraph(..., required_output=Disposition.CONSTRUCT)` with a constructed-DNA
  terminal. Do not invent a sequencing output for them. The graph renderer and site
  build check their construct endpoint separately from NGS readiness.
- **`catalogue/`** — scraped worklist of protocols from scg_lib_structs
  (`tools/fetch_scg_lib_structs.py`, network, cached). `properties.tsv` drives the public
  chemistry finder: every `ours.tsv` directory must choose a profile and record overrides;
  `tools/properties.py` rejects missing facets and vocabulary drift during the normal build.
- **Website** — `build_site.py` builds every page but publishes only the front page,
  finished schematic pages, their main research note (linked quietly from the schematic),
  and files those pages deliberately link to. Other reference notes, evidence logs,
  catalogue internals and work in progress stay out of public navigation
  and search; never publish `_data/`, `pdf/`, caches or `ref/` data files.
  Broken relative links fail the build. A diagram page whose build needs a missing source
  is omitted (a stand-in page explains why). `index.html` is a searchable list of the
  eligible schematics from `catalogue/ours.tsv`. Notes-only and disabled entries
  remain in the maintainer catalogue.
- **`ref/concepts/`** — recurring chemistry (Tn5, template switching, small-RNA ligation,
  RT, padlock) written once; most new protocols are a new front end on one of these.

## Rules that are easy to break

Apply these rules whenever reviewing an existing protocol, writing a new one
or changing a shared renderer. Apply them to disabled previews during repair.
Record a user's manual checkoff and any qualification with its date in
`catalogue/manual_protocol_reviews.md`. Append later judgments so the log
preserves the standard applied at the time.

- **A finished schematic needs sequence in a visible reaction step.** The site
  verifier requires at least three consecutive known bases on one displayed
  strand in the input or output of a visible reaction before publication.
  Final-library panels, closed details and placeholder-only reactions do not
  satisfy this check. Use reviewed source evidence for the displayed sequence.
  When auditing an open production workflow, inspect every output for
  carried sequence and molecular continuity. The presentation audit reports
  placeholder-only outputs. Mark checked pages with
  `data-check-reaction-output-sequence="true"` to require concrete sequence in
  every open production output at build time. Direct previews always apply
  this output check and require a visible production reaction. Test that the
  retained sequence
  features survive their handoffs, and state which final junctions the
  available intermediates can establish.
  Mark standalone analytical or comparison workflows with
  `workflow_panel(..., reference=True)`. They remain visible and do not supply
  sequence for publication. Graph rendering derives this distinction for
  precursor paths. A reagent prepared for direct use in production can qualify,
  while an analytical branch that supplies only a measured condition cannot.
  Set catalogue status `disabled` to skip a known-broken protocol in the normal
  schematic build and exclude it from the public list, search and protocol count.
  When the user requests direct URL access for a disabled protocol, register it
  in `DIRECT_PREVIEWS` in `build_site.py` and label its schematic as a preview.
  Try a source-backed repair first. Keep the directory and source notes available
  for local repair and record the outstanding blocker in its review. Synchronize
  the matching `our_status` rows in `catalogue/scg_lib_structs.tsv` after a status change and run
  `python3 catalogue/tools/selftest.py`.
- **Never hand-type sequence columns.** Any multi-strand panel is a `chemdraw.Scene`:
  give strands 5'→3' and place them with `sc.anneal(..., pair=(segA, segB))`; the Scene
  computes columns and raises if bases don't pair. Anchor marks/arrows to segments.
  `Row(indent=...)` and `markers([(col, ...)])` are legacy — don't add new uses.
- **Assign PCR primers even when binding geometry is open.** Give each PCR
  an ordered primer sequence, source-backed family with variable positions,
  or a step-specific source explanation in the graph-owning module's
  `PCR_PRIMER_EXCEPTIONS` mapping. Names and geometry limitations alone
  do not satisfy the primer audit. Run `tools/audit_pcr_primers.py` for
  affected protocols and use the catalogue queue for existing errors.
- **Show library chemistry before sequencing.** The default page shows a
  concise introduction, the connected molecular workflow and then the
  sequencing readout. A jump link can point to the readout from the intro.
  At the readout, show the final structure, read directions, identifier
  positions and consequential source limits as far as the evidence supports them.
  Use the open workflow to show how the production material acquires those
  features. Keep bench instructions and repetitions of an unchanged
  molecular state in closed disclosures or the research notes. Do the
  same for full reaction conditions, alternate material outcomes, detailed
  provenance and detached reference diagrams. Keep a necessary source
  discrepancy visible. Use separate labelled disclosures for independent
  molecular workflows. Keep the actual read assignments visible even when
  their primer-site calculations are folded. A numbered bench procedure
  cannot serve as the open molecular walkthrough. Write open captions around
  what happens to the molecule and keep instructions to the operator in
  the written procedure. Replace a generic “Molecular details” section with
  disclosures named for the material, contact or comparison inside. Put
  the closed supporting material after the route it explains when possible.
  Keep the purpose of each read and index with the final library and read
  table, below every workflow that makes a library shown there. Use the
  shared read-content renderer and mark the complete view with
  `<section id="sequencing-readout" class="sequencing-run">`. The build
  checks the order for finished sequencing pages and direct previews.
  Give each identifier one label per diagram. Use the same short name
  in the read description when it helps locate that identifier.
  Use the graph-driven `SequencingReadout` for linear library readouts.
  Show supported sequencing-primer sequences and their entry directions
  on the open final-library diagram, with coordinate-aligned labels beneath
  the molecule. Label candidate contacts and keep full primer orders folded.
  Use `tools/audit_sequencing_readouts.py` to check the catalogue for
  modelled contacts that are missing from the open readout.
  Distinguish an identifier carried
  by the molecule from an index read actually reported by the source.
  At the diagram, say which preparation it represents and which parts of
  the readout are observed or inferred. Keep citation trails and repeated
  explanations in the supporting material. Apply the same caption rule to
  shared renderers. Every open reaction
  should explain a change to the retained molecule, a contact needed for
  such a change, or a selection that determines what reaches sequencing.
  Fold any molecular detail that interrupts this route under a label
  describing its material or purpose. Group related reference diagrams under
  one closed disclosure with separately labelled views inside. Check the
  visible disclosure labels for clutter and duplication as well as their
  contents. Keep the route between the readout and its molecular explanation
  clear. Place optional settings and primer-site tables below the open route
  when the visible diagram and summary already explain the read assignments.
  Review the assembled page with all
  disclosures closed, including any sections added during the site build.
  Verify that a reader can explain what each reported read or index
  measures and how the retained molecule acquired the features that allow
  that readout. Record the readout location, named starting material,
  retained endpoint and consequential uncertainty. A clean presentation
  score or earlier chemistry sign-off does not substitute for this review.
  Reopen presentation sign-off when a user reports a first-reading problem
  or a change affects the assembled default view. Before signing off, open
  the supporting disclosures one at a time to verify that alternate outcomes,
  written procedures and independent molecular views are still findable.
- **Keep reaction conditions with their steps and out of the graphical flow.**
  Put conditions on their corresponding reaction labels for immediate hover
  and keyboard focus, and collect
  them in one closed section after the diagrams. Keep each distinct condition
  and show an identical action and condition once in the section. Check
  titles, strand labels, starting-state labels, captions and surrounding
  prose for leaked temperatures, times, amounts, buffer recipes and cycle
  programs. Keep bench instructions in closed support. A setting that
  determines which molecule is retained or explains a consequential
  source discrepancy can stay with that change.
- **Draw each retained molecular route as one connected workflow.** Use one
  representative molecule through the relevant changes, from the named
  starting state to the retained product. Show every change needed to
  connect adjacent states, including handoffs and selections that determine
  the endpoint. Fold unchanged handling with the full graph when material
  continuity is established. Use graph material identity to check handoffs,
  including when their drawn bases look identical. Keep companion molecules
  where they participate in a reaction or explain the endpoint. Put other
  copies and independent support in closed views. Give genuinely distinct
  library routes their own names. Keep open bench text out of and between
  workflow diagrams. Put conceptual explanations before the route or in
  supporting material. An explanation cannot substitute for a modeled
  reaction or handoff. Web views and movie shots use declared graph
  materials and steps for their molecular inputs and outputs. A change of
  panel or shot does not establish a molecular transition.
  Screen the assembled catalogue for split flows and
  condition text with `python3 tools/audit_protocol_presentation.py --site _site --flow`.
  Resolve each relevant finding before accepting a page. The site build
  rejects splits on graph-derived routes. Use the flow screen to inspect
  manually assembled diagrams whose graph identities are unavailable.
  Review the reported material handoffs and visible Nextera or Tn5
  uncertainties against the study's actual adapter and sequencing sources.
  Keep the two insert strands of a duplex on adjacent rows. Place short
  adapter strands at the ends they bind, and keep annotations outside
  the paired insert rows. Preserve real gaps and nicks in the geometry.
  For a canonical Tn5 product that depicts both non-transferred mosaic-end
  strands, use `compact_gapped_duplex` and keep each short strand on the
  row of the recessed strand across the nine-base gap. The graph verifier
  checks the paired regions, both gaps and the rendered rows. Trace gap
  filling from the two incoming strands and preserve their orientation.
- **Show each distinct library readout once.** Use one primary diagram for each
  distinct library and readout. Put the sequenced construct and read directions
  on that diagram when the model supports them. Keep one visible label per
  feature or reaction, and use the read summary or a closed primer table for
  details that would otherwise repeat it. Review repeated labels across stages,
  including headings, arrows, captions and repeated copies of the same duplex.
  Show one representative example when variants share the same molecular route
  and read interpretation. Keep additional source variants in the notes. Show
  multiple examples when the difference changes a reaction, an identifier's
  position or the way a read is interpreted.
- **Name reagents by their role in this preparation.** Explain on first use what
  a borrowed or commercial oligo does to the molecule being drawn. Keep its
  exact order, catalogue identity and kit of origin in the primer or source
  details. Distinguish the PCR primer that builds a read site or index from the
  sequencing primer that uses that site. Surface source-supported bases,
  termini and contacts in the diagram, including clearly marked inferences.
  State remaining uncertainty at the specific end, contact, oligo or read it
  affects. A general label such as “outer geometry unassigned” cannot stand
  in for known molecular features or a supported local reconstruction.
- **Keep unrelated molecules visibly separate in reaction states.** Use one
  single strand, duplex or molecular complex as the main view of each state.
  Pair aligned strands through `chemdraw.Scene.anneal()`, including a short
  verified contact when the rest of the molecule is unresolved. Mark genuine
  unpaired spans explicitly. When a reaction or inventory needs multiple
  independent molecules, draw separate labelled groups with space between
  them. Preserve their physical presence in the graph. Use shared coordinates
  only for a documented molecular relation.
- **Account for strands and intervals across steps.** Follow the existing
  molecule and each known segment through the next state. Identify the operation
  that removes, separates, copies or chemically changes any segment that
  disappears from the retained view. Record co-retained and excluded material in
  the graph and use labelled disclosures when their diagrams interrupt the
  main route. Distinguish a diagram that zooms to a local contact from a product
  that physically lost the surrounding material. Check both standalone and
  reaction diagrams with the pairing linter. If a degenerate base class
  establishes a contact or stopping boundary, use `iupac_complement` for the
  complementary class and verify the stated relationship.
- **A reaction is a `chemdraw.Workflow`, not several unrelated panels.** Start from one
  `MolecularState` and call `react()` for each operation; it automatically uses the prior
  output as the next input. Render it once with `workflow_panel()`. Reserve `panel()` for
  a molecular state such as a final library or primer-binding view.
  When a compact walkthrough shows a reaction or material from the full graph, reuse
  the graph's molecular state. Label a conditional comparison with its own source scope.
- **Overlap extension uses the annealed pair as its template.** Declare dNTPs
  carried into the extension with `InputRole.NUCLEOTIDES` so they appear in the
  reaction without being counted as overlap-fragment inputs.
- **Unknown sequence can have known geometry.** Use a paired placeholder region
  for a duplex whose insert bases are unknown. Preserve known ends and strand
  polarity in the drawing. For example, end-repaired DNA can be blunt, and a
  dA-tailed duplex has one 3′ dA overhang on each strand at opposite ends.
  `endprep.blunt_duplex_scene()` and `dA_tail_only()` can preserve independent
  5′ end states. Use `None` for an unassigned phosphate state.
- **PCR geometry must match the evidence for the incoming material.** Use exact
  or regional geometry when their contact and precursor requirements are met.
  Declare two distinct structural oligo inputs, or one when the geometry
  identifies a single primer species used for both ends. For a supplied
  primer mix, declare its oligo contributions as components of the same stock.
  Use `PCRGeometry.single_contact` for one verified site on a specified strand
  of a source-qualified duplex, with the opposite site unresolved. A footprint on
  a representative sequence belongs in a conditional reference view when the
  actual precursor is unresolved. The local contact check covers paired bases
  only. Keep the full PCR unresolved until both sites and the relevant product
  relation can be verified. For a single strand or asymmetric founder
  scene, use `StrandPCRGeometry` with the actual template state, named
  strands and structural primer inputs. For a closed circle, use the
  strand name `circle` and preserve the closed material. If several
  templates continue in the PCR, name the material carrying the contact.
  Set `symmetric_species=True` when the source uses one primer species
  for both roles. Declare that oligo once. The local checks leave the
  full PCR unresolved. For source-specified deoxyuridine in a DNA primer,
  record its zero-based position in the physical primer and retain the
  U. Validate a stated 5′ modification against the drawn primer input.
- **Component inventories preserve the source stock.** Use an unchanged generic
  step for co-present views of one supply. Keep formulation and allocation
  limits visible. For unresolved physical operations, keep the specific evidence
  limit on the reaction. Source-known operation types can still have unknown
  products, ends or geometry.
- **Adapter ends are part of the ligation-ready state.** Use
  `AdapterLigationGeometry` with `Workflow.ligate_adapter()`: draw source-known cohesive,
  blunt, splinted or single-strand end geometry (including polarity and bases when known),
  or construct an explicit `unavailable(...)` state when the authoritative source does
  not disclose it. The sealed product is a separate state with its exact junction marked.
  Use the retained graph substrate in the ligation-ready view when it is represented.
  Mark only source-qualified ends. If a view shows multiple potential contacts,
  pass `contact_pairs` with the marked adapter and substrate ends for each intended
  cohesive contact. Annotate outgoing ends for later reactions separately. Put
  mutually exclusive classes and conditional references in separately scoped
  views so a match in one cannot validate another. The cohesive-end warning
  checks sequence and polarity compatibility for the selected contacts.
- **SVG geometry comes from model semantics, not punctuation.** `Scene` marks strands,
  binding spans and process arrows as typed row visuals; shared rendering supplies arrow
  boxes, proportional-font comments and segment hover name/length/Tm. Do not draw `^^^^` or
  `<--------` in new SVG-specific code or hand-write tooltip values in page builders.
- **Import canonical sequences** from `illumina` / `nextera` rather than retyping them.
- **Facts in Markdown come from the model:** `{{= module.EXPR }}` and
  ```` {{oligo: module.fn()}} ```` are expanded by `build_docs.py`; every lib and protocol
  module is in scope, and an unresolvable fact is a build error. Don't hard-code numbers
  in prose that the model can compute.
- **Prepared library/cDNA inputs have explicit upstream provenance.** When a source
  consumes another named protocol's product, use a versioned `protocol_handoff`
  import or an explicitly unvalidated `declare_input_origin` link. Select the actual
  intermediate (for example pre-fragmentation cDNA), never a similarly labelled final
  indexed library. Source owners expose produced material exports; preserve features,
  uncertainty and exact source-version limits. Intermediate-only components may end
  with `required_output=Disposition.STORED`; this does not satisfy an NGS endpoint.
  Run `tools/audit_protocol_inputs.py` to keep the cross-protocol review inventory
  current. Method ancestry/shared primers alone never authorize a material import.
- **Sequencing primers are declared** by reference (`seqprimers`), and `sp.section()`
  derives where they bind; a declared primer without a site fails the build unless the
  protocol says why.
  When an exact primer plan has confirmed reads and other roles with unresolved acquisition,
  declare those other roles in `SequencingPlan.unassigned_roles`. Keep observed run cycles
  separate from physical barcode lengths and compatible kit settings.
  Use `read_length_basis` when the declared counts come from a source minimum or
  recommendation. Preserve processed read lengths in the read handling description.
- **Identifier meaning is structured data.** Attach a `chemdraw.feature(...)` to every
  barcode, sample index and UMI segment. Do not infer meaning from `cbc`/`umi` colours,
  placeholder letters or prose names. Preserve feature identity through transforms and
  derive read-cycle spans with `seqprimers.feature_spans()` from declared run lengths.
- **Put invariants in construction functions, not tests.** Derive complements and adapter
  assemblies, use `Scene` to reject invalid pairing, and let sequencing-page generation
  fail when primers do not land. Tests are for source transcription or behavior that the
  model cannot enforce; do not restate constants or prose as checks.
- **Drawing convention:** the bottom strand is the plain complement (not revcomp),
  written left to right as `3'-…-5'`. Placeholders (barcodes, linkers, inserts) are never
  complemented as bases — that is a property of the `Segment`; their complements render
  lowercase.
- **Uncertainty is a constructor property, not prose:** uncertain helpers must create
  inferred segments by default, so callers cannot accidentally render them as established.
- **Evidence marking** in notes: 🟢 verbatim from source · 🟡 derived/inferred · 🔴 not
  published. On pages, inferred regions need all three: a preamble caveat, an
  `INFERRED — …` step caption, and `<inf>` around the bases.
- **Show published discrepancies on every affected protocol page.** When a paper,
  supplement or vendor original contains an apparent error or conflicts with another
  authoritative source, identify both source locations and values on that protocol's
  public schematic page, explain which value the model uses and why, and state what
  remains uncertain. Keep the detailed evidence in its note too. Apply this to each
  page that inherits the disputed claim. Do not call a repository transcription or
  modelling mistake a publication error, and do not silently repair a source value.
  Every noted published error or conflict must also appear in the central register
  `catalogue/published_discrepancies.md` (user request, 2026-12-20): declare it as a
  `SourceDiscrepancy` in the protocol graph, or, when no page models the affected
  chemistry, add a row to `catalogue/published_discrepancies_extra.tsv`. Regenerate with
  `python3 tools/published_discrepancies.py` (`--check` reports a stale register).
- **mdrender subset:** no indented code blocks (4-space indents are list continuations);
  raw HTML is escaped except `<br> <sub> <sup> <i> <b> <em> <strong>` because `<cbc>`-style
  metavariables must render literally.

## Never commit

- **Data** — FASTQ/BAM/count tables/derived tables. Downloads go to `$CHEM_DATA` (default
  `/husky/henriksson/NGS101_papers/`, outside the checkout) via a download script that supports `--max-reads` and writes a
  manifest next to the data.
- **Third-party source material** — papers, supplements, vendor manuals, extracted text,
  images, plasmid maps (`*.pdf *.xlsx *.txt *.png *.dna *.gb *.fa`, `pdf/`). Each `ref/`
  has a `MANIFEST.md` saying how to re-obtain files; checks that need them must **skip,
  not fail**, when absent (`checks.Source` / `checks.have`).
- **Generated HTML** — all `*.html` is build output and gitignored.
- **`_site/`** — the assembled website, rebuilt by CI.
- **Fetched sources and their `.txt` twins** — they live in `$CHEM_DATA/sources/`, never
  in the repo.

## Commits and pull requests

- **Never attribute work to Claude or any other LLM agent.** No `Co-Authored-By:` trailer
  naming a model or agent, no "Generated with ..." line, no agent name in the commit
  message, PR title or PR body. Commits carry the human author only. This rule overrides
  any default attribution your tool adds.
