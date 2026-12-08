# Maintainer guide

Detailed build, model, source-reading, and handover guidance for repository contributors.
Coding agents should start with [AGENTS.md](AGENTS.md); project-level decisions are in
[DESIGN.md](DESIGN.md). The short [README.md](README.md) is for readers of the project.

Base-by-base documentation of sequencing library chemistries — what the DNA construct
actually looks like at every step of a protocol, drawn in the idiom of the Teichmann lab's
[scg_lib_structs](https://teichlab.github.io/scg_lib_structs/) pages.

Project-level presentation and modelling choices are recorded in [DESIGN.md](DESIGN.md)
so they can be reviewed independently of the implementation.

Each protocol gets a set of reference notes and one generated HTML page. The sequences and
diagrams are **generated from a segment table, not hand-written**. Intended invariants are
enforced by the functions that construct and render the model; tests cover only properties
that cannot be made true by construction.

## Why it is built this way

Hand-aligning a dozen near-identical duplex ladders is exactly the kind of work that goes
wrong silently: a reverse complement written backwards, a primer arrow two columns off, an
annotation row that drifts the moment a segment length changes. Several real errors were
caught this way during the first protocol — a primer line double-counting an overlap
between two adjacent sequences, an adapter strand written 5'→3' where it should have been
3'→5', a junction base on the wrong strand.

So: define the construct once, derive every diagram from it, and make invalid structures
unrepresentable in the construction API.

**No hand-typed columns.** Any panel with more than one strand is a `chemdraw.Scene`: each
strand is given 5'→3' as ordered, and placed by naming which of its segments pairs with
which segment of a strand already drawn (`sc.anneal(..., pair=("oligo-dT", "polyA"))`).
The Scene computes every column, draws the antiparallel strand reversed, and **raises** if
any drawn column does not base-pair. Marks and arrows are anchored to segments, not columns.
`Row(indent=...)` and `markers([(col, ...)])` are legacy; don't add new ones.
`tools/lint_pairing.py` (run by `tools/selftest.py`) checks every generated page's labelled
duplexes as a backstop. Current protocol pages use the semantic drawing model; nothing in `lib/` or any
`tools/build_page.py` positions sequence by a typed column any more.

**Facts in prose come from the model too.** A Markdown note writes `{{= crisprmip.PROBE_LEN }}`
or ```` {{oligo: crisprmip.probe_construct()}} ```` and `build_docs.py` substitutes the
computed value (`lib/mdfacts.py`). Every lib and protocol module is in scope. A fact that
stops resolving is a build error, so prose cannot quietly disagree with the chemistry it
describes -- which is how the notes came to state a 6-nt index that was really 8, and a
closed circle of 238 nt that was really 237.

**Sequencing primers are declared, not described.** Read 1 / Index 1 / Index 2 / Read 2 live
once in `lib/illumina.py` and `lib/nextera.py`; a protocol lists which it uses by reference
(`lib/seqprimers.py`) and `sp.section()` computes, from that page's own final library, which
strand each primer anneals to, what it covers and the first bases each read reports. A
declared primer with no site -- 3' end exact over >= 18 nt -- fails the build unless the
protocol declares why.

**One directory per protocol, named for its defining paper.**

```
<protocol>__<doi, with every "/" replaced by "+">
smart-seq2__10.1038+nmeth.2639
```

Protocol names collide and get reused; a DOI does not, and every preprint has one from the
day it is posted. `catalogue/ours.tsv` is the single record of which protocol lives in
which directory, and the catalogue self-test rebuilds every directory name from it, so the
name on disk and the paper it claims cannot drift apart. `catalogue/README.md` explains the
scheme; `catalogue/scg_lib_structs.tsv` is the worklist of what is out there.

## Layout

```
.
├── index.html               landing page: searchable protocol list, work in progress (generated)
├── build_index.py           builds it from catalogue/ours.tsv + the notes; runs the suites
├── build_site.py            builds every page and assembles the website in _site/
├── .github/workflows/pages.yml   builds and deploys the website on push to main
├── lib/                     shared, protocol-agnostic
│   ├── chemdraw.py          Segment / Construct, duplex rendering, Tm
│   ├── illumina.py          canonical Illumina + NEBNext sequences (verbatim, sourced)
│   ├── nextera.py           Tn5 / Nextera: ME, s5, s7, index + read primers, 9-bp gap
│   ├── rt.py                reverse transcription, oligo-dT, TSO / template switching
│   ├── plasmid.py           GenBank parsing, restriction digest, primer binding, amplicons
│   ├── crispr.py            U6/scaffold landmarks, guide oligos, cloning simulation
│   ├── padlock.py           padlock / MIP capture, gap-fill, circularisation
│   ├── endprep.py           end repair, opposed dA tails, compatible TA ligation
│   ├── hairpin.py           self-pairing oligos and site-specific loop opening
│   ├── dumbbell.py          covalently closed hairpin-ended sequencing templates
│   ├── restriction.py       typed restriction cuts, cohesive-end fill and junctions
│   ├── telomere.py          chromosome 3′ overhangs, repeat phases and affinity capture
│   ├── protocol_graph.py    typed material/reagent DAG + publication completeness contract
│   ├── protocol_views.py    graph-targeted highlights, detail views, source notices
│   ├── seqprimers.py        Read 1/2 + index primers, located on a library by computation
│   ├── mdfacts.py           {{= ...}} computed facts inside the Markdown notes
│   ├── page.py              shared stylesheet and page scaffolding
│   └── checks.py            self-test harness + checks true for every protocol
├── protocol_families/       remaining shared Chromium partition helper
├── ref/                     shared reference material
│   ├── concepts/            chemistry that recurs across protocols, written once
│   │   ├── tn5-tagmentation.md
│   │   ├── template-switching.md
│   │   ├── small-rna-ligation.md
│   │   ├── reverse-transcription.md
│   │   └── padlock-circularization.md
│   ├── scg_lib_structs_style.md   the house style, reverse-engineered
│   ├── SPLiT-seq.html             archived style exemplar
│   └── page_format.css            its stylesheet
├── catalogue/               what exists out there, and what we have tackled
│   ├── scg_lib_structs.tsv  the scraped worklist (protocol x paper), built by tools/
│   ├── ours.tsv             our own coverage -- and the source of the names below
│   └── README.md            the naming scheme and the worklist, with live counts
│
├── <protocol>__<doi>/       one directory per protocol, named for its defining paper
│   ├── 0*.md                reference notes, one per source
│   ├── *.html               the generated page
│   ├── ref/                 protocol-specific reference material, where there is any
│   └── tools/
│       ├── <chem>.py        segment definitions for this chemistry
│       ├── build_page.py    emits the HTML
│       └── selftest.py      shared checks + this protocol's checks
│                            wrapper-free protocols put page + checks in <chem>.py
```

## Using it

```sh
# self-tests -- run first, and after any edit. Every suite is found, so nothing here
# needs updating when a protocol is added or a directory is renamed.
for t in */tools/selftest.py */*/tools/selftest.py; do python3 "$t"; done
python3 tools/protocol.py test fisseq__10.1126+science.1250212  # one-module pilot
python3 tools/protocol.py audit fisseq__10.1126+science.1250212 # in-memory graph and page checks
python3 tools/selftest.py                 # Markdown renderer, computed facts, docs build
python3 tools/lint_pairing.py             # every page: drawn duplex columns must base-pair

# the diagram pages
for b in */tools/build_page.py; do python3 "$b"; done
python3 tools/protocol.py build fisseq__10.1126+science.1250212

# reading sources for a protocol (details: AGENTS.md, "Reading sources")
export CHEM_DATA=/husky/henriksson/NGS101_papers
python3 tools/get_sources.py "sci-CAR-seq"    # paper, preprint, supplements -> $CHEM_DATA/sources/<slug>/
python3 tools/doctext.py DIR                  # PDF/DOCX/XLSX/HTML -> FILE.txt (get_sources does this)
# Always run this when reading a paper and its supplements for a protocol. It lists every
# oligo-looking sequence as written (modifications kept), with its nearby name, matching
# lib/ sequences and context. It is a reading aid for a person or LLM, not page content
# or evidence: verify each relevant hit in the original source before using it.
python3 tools/scrape_primers.py DIR             # or files; --tsv, --known-only, --max-hits
python3 tools/scrape_primers.py DIR --find AGATGTGTATAAGAGACAG  # where does an oligo occur
# rebuild/check the source-review ledger for pages that still report unresolved oligos
python3 tools/audit_missing_oligos.py --write
python3 tools/selftest_source_oligos.py        # local text twins: exact graph oligo inputs
python3 tools/selftest_source_oligos.py <dir>  # one protocol; absent defining text SKIPs
# A printed unknown-width [barcode] may match only model N positions, with all
# fixed flanks agreeing in a whole parsed strand. That does not verify the chosen
# barcode length or chemical modifications; check those in the originals too.

# the catalogue of what exists (network; cached, so re-running is cheap)
python3 catalogue/tools/fetch_scg_lib_structs.py

# every .md note -> a sibling .html, plus notes.html; then the front page
python3 build_docs.py                     # regenerates all note pages
python3 build_index.py                    # regenerates index.html

# or all of the above plus the deployable website in _site/ (see "Website")
python3 build_site.py
```

Run the self-tests first and after any edit. Each one runs the shared checks plus its own,
so a change to a shared sequence is caught by every protocol that depends on it.

### Keeping the HTML current

Every `.md` in the repo renders to a sibling `.html`, and `notes.html` indexes them all.
One command does the lot, and it only rewrites files whose content actually changed:

```sh
python3 build_docs.py            # render anything that changed
python3 build_docs.py --check    # exit 1 and name the stale pages; nothing written
python3 build_docs.py --force    # re-render everything
python3 build_docs.py --list     # list the notes it would render
python3 build_docs.py crispr-mip__10.1101+2024.03.28.587082/01_crispr-mip.md
```

`--check` is the one to put in CI or a pre-commit hook: it fails if a `.md` was edited
without regenerating its page, so the HTML cannot silently drift from the source.

The renderer is `lib/mdrender.py` — a small dependency-free Markdown subset, because none
of python-markdown, mistune, commonmark or markdown-it is installed and the repo takes no
third-party dependencies. It covers what the notes use: ATX headings with anchors, GFM
tables with alignment, fenced code, blockquotes, nested lists, rules, and inline
code/bold/italic/links/autolinks. Two deliberate departures, both forced by the content:

- **No indented code blocks.** Every code block here is fenced; all 84 four-space indents
  in the notes are list continuations, so an indented line is continuation text.
- **Raw HTML is escaped except for `<br> <sub> <sup> <i> <b> <em> <strong>`.** The notes
  use angle brackets as *metavariables* far more often than as markup — `<cbc>`,
  `<seqid>`, `<align>`, `<inf>` — and those must render literally rather than vanish into
  the DOM.

Links to `.md` files are rewritten to `.html`, so the generated site navigates the same
way the sources do. `tools/selftest.py` pins the supported subset by example and then
renders every real note in the repo, asserting that tags balance, that each source table
and fence becomes exactly one element, and that no markdown is left unconsumed.

No dependencies beyond the Python standard library.

## Website

The generated pages are published as a static site on GitHub Pages. One command builds it:

```sh
python3 build_site.py              # every page, then _site/, then a link check
python3 -m http.server -d _site    # preview at http://localhost:8000/
```

Citation counts on the index come from the dated, checked-in
`catalogue/citations.tsv` snapshot. Refresh it deliberately—not during a normal build—with
`python3 tools/fetch_citations.py`; `OPENALEX_API_KEY` is optional and is never stored.
Run that command whenever a defining DOI is added or removed. The offline index build
requires a snapshot row for every defining DOI, so citation coverage cannot silently lag
behind the protocol catalogue; an unresolved DOI is retained as an explicit blank row.

`build_site.py` runs every local `build_page.py` and wrapper-free protocol module,
then `build_docs.py` and
`build_index.py`, and copies into `_site/` (gitignored) only the public front page, finished
diagram pages, a `.nojekyll`, and the few files of ours those pages deliberately link to.
The main research note for a finished schematic is available through a quiet link on that
schematic page. Other reference notes and work in progress remain in the repository and are
not public site navigation or search content. It never copies third-party material --
nothing from `_data/`, `pdf/`, the catalogue's download cache, archived exemplars such as
`ref/SPLiT-seq.html`, any `ref/`
data file, or a file type `.gitignore` treats as source material. It then checks that every
relative link and anchor in `_site/` resolves, and fails if one does not.

The explicitly unlisted retrieval helper is `source-downloads.html`. The site build
runs `python3 build_source_downloads.py` to generate it from the outstanding requests
in `geturl.txt`; update that ledger and remove fulfilled requests there. The helper
has no link in the index, shared navigation or protocol search, and carries a
`noindex,nofollow` directive. It remains accessible by its direct URL. Only request
links and context are published; downloaded originals and raw ledgers stay outside
the site.

**The front page** (`index.html`) is built from data, not a hand-written list:

- **Published protocols** -- every row of `catalogue/ours.tsv` with `section` = `published`,
  in a compact table led by chemistry filters rather than a name search. The filter data are
  `catalogue/properties.tsv`: sixteen closed facets covering indexing, assay, platform,
  partitioning, input, fragmentation, adapter installation, amplification, topology,
  strand handling, identifiers, reads, selection, conversion and availability. A derived
  bulk/single-cell/spatial facet comes from partitioning and identifier semantics rather
  than another hand-maintained field. Profiles
  supply shared facts and each row records only its differences. `properties.load()` expands
  and validates the records; a missing protocol, empty facet or unknown value stops the
  build. Options within a facet are OR, while facets combine with AND. An unobtrusive text
  search remains for titles, aliases, papers and descriptions. Filter state is kept in the
  URL, so a result set can be linked.
  Reviewed workflows can use `unassigned in model` for any unresolved facet;
  this does not claim a source omitted the detail. `not yet curated` remains
  notes-only. Unknown model partitioning must also leave the derived scale
  unassigned. A public page still needs the normal source-inventory and graph
  publication checks, and its molecular/readout limits remain visible.


  Only eligible schematics appear in public navigation and search. Notes-only and
  disabled entries remain available in the maintainer catalogue. The index is JSON embedded in the page and
  filtered by vanilla JavaScript: no library or network, so it works from `file://` too,
  and without JavaScript the full list is still shown. Reference-note bodies are never
  embedded.

Each entry's title is its directory's `protocol` in ours.tsv; its blurb is the first
paragraph of its first note that describes the method (preferring the `## 1. What it is`
section), kept in the search data rather than printed on every entry. A new protocol appears
by name from `ours.tsv`; its title becomes a link when a page builder produces a
finished schematic.

When adding a protocol, add its row to both `catalogue/ours.tsv` and
`catalogue/properties.tsv`. Choose the closest named profile, then override every facet
where the protocol differs. In particular, keep **library amplification** separate from
**how an index is introduced**, and keep **adapter architecture** (TruSeq, Nextera, custom)
separate from **adapter installation chemistry** (ligation, Tn5, PCR, template switching).

**In CI** (`.github/workflows/pages.yml`, on every push to `main` and on demand) the runner
has only what is committed. The self-tests skip what needs a third-party file, and the
diagram pages whose build scripts need one (plasmid maps, for CRISPR-MIP, CRISPR-UMI and the
pooled-screen page) fail with their "missing source" message; the site is built without them
-- the index does not link them, and a short stand-in page at their address explains why,
so a link from another page still lands. Those pages are therefore only complete in a local
build that has the sources.

**Turning it on** (once the repository has a GitHub remote): Settings → Pages → Build and
deployment → Source: **GitHub Actions**. The next push to `main` (or a manual run of the
"Pages" workflow) builds and deploys the site.

## Prioritizing step-by-step presentation reviews

Start the review with every disclosure closed. Find the sequencing readout
from the top of the page and check that its final construct, read directions,
identifiers and limitations are understandable. Then follow the open
molecular workflow and check how the represented material acquires those
features. Move bench instructions, repeated unchanged states and independent
reference workflows to labelled disclosures or the research notes.
For each reviewed page, record the location of the experimental readout,
the start and endpoint of the open molecular workflow, and any unresolved
detail that affects their interpretation. Check the assembled HTML for any
readout or secondary material added during the site build.
Use offline triage to choose a bounded review batch.

```sh
python3 build_site.py                         # refresh generated page inputs
python3 tools/audit_protocol_presentation.py  # top 30 finished published pages
python3 tools/audit_protocol_presentation.py --built-only --exclude-source-blocked
python3 tools/audit_protocol_presentation.py --restoration-queue --limit 20
python3 tools/audit_protocol_presentation.py --format tsv --output /tmp/presentation.tsv
python3 tools/audit_protocol_presentation.py --format json --output /tmp/presentation.json
python3 tools/audit_protocol_presentation.py --site _site --limit 20
python3 tools/audit_protocol_presentation.py --first-view --site _site --limit 20
python3 tools/audit_protocol_presentation.py spatial-vdj__10.1126+science.adf8486
python3 tools/selftest_presentation_audit.py
```

The default scans sibling generated schematic HTML for finished published entries;
`--site` instead inspects an assembled site's files. It never executes a protocol
module, fetches an article, calls an LLM or rebuilds a page. Rebuild first when
comparing a change; JSON includes the input HTML SHA256. Missing build outputs
score100 **as a separate build/discovery queue**, not a verdict on the protocol.
Use `--built-only` for presentation-only work or `--include-unfinished` to inventory
notes/draft entries too. Explicit directory arguments can inspect any catalogue row.
The readout-depth column counts distinct visible workflow reaction labels
before the first recognized readout heading. A blank entry leaves custom
headings and construct-only pages for manual inspection.
Use `--first-view` to prioritize expanded secondary material and pages
whose readout follows the workflow without an early link. The
`visible_readout_link` column identifies a link before the first visible
reaction to a unique, visible heading or section with a recognizable
readout label. This checks navigation. Read assignments and the route
still need first-reading review.

For sign-off, inspect the assembled page with all disclosures closed.
At the top, identify what each read or index measures and which parts of
the final structure are inferred. Require the read and index summary
above the workflow even on pages with a working early readout link.
Then follow the retained molecule
through the open diagrams. Fold bench instructions and separately label
independent molecular details. Inspect the visible disclosure labels
and group related reference views under one closed section. Keep optional
read settings below the open route when the summary and diagram already
explain the reads. Open each support disclosure to verify what its label
promises is still there.
Record the actual first-view route and
its limits. Recheck a prior sign-off if the default view changes or a
reader reports an issue.

For a default workflow that starts from an already represented intermediate,
pass `first_view=((endpoint, starting_material),)` to `protocol_graph_panels()`.
Both entries are graph material IDs. The starting material must be on the
display spine leading to a retained production endpoint. The renderer keeps
the complete preparation in a disclosure and displays its validation warnings
outside it. Check the first view for visible sequence and retain any source
discrepancies that affect its library or readout.

Use `--restoration-queue` for disabled published entries. It sorts private previews
with passing visible-sequence checks first, then uses recorded source-review
blockers to prioritize inspection. Build the candidate's private preview directly
before relying on its rendered result. Check the current graph and all applicable
originals before restoring a catalogue entry. The count of unread originals
covers sources already listed in the review.

For a wrapper-free protocol, `tools/protocol.py audit <protocol-dir>` checks the
default graph, visible reaction sequence and duplex pairing in an in-memory
render. It exits with status 1 when those checks find a hold. Compare the
specific findings with the source review before considering restoration.

Higher0–100 scores mean earlier inspection. The additive contributions are:

| Signal | Maximum points |
|---|---:|
| No initially visible native reaction steps |30 (12 for a single step) |
| No initially visible native strand states |25 |
| Fraction of reaction outputs without strand drawings |25 |
| Fraction without detected fixed sequence |15 |
| Workflow in closed details with fewer than three visible steps |10 |
| More than250 visible prose words per sequence-bearing step |10 |
| Explicitly unmodelled graph steps |6 |
| Declared molecular/geometry/readout limits |6 |

Contributions are capped at100. Fixed-sequence detection requires at least six
ACGT/U characters across a native state; it is a heuristic, not transcription
validation. Native topology/fold bases also count. Role-only diagrams may be
entirely appropriate when sources constrain the available detail; inspect them
rather than inventing DNA to lower a score. Variable inserts, barcode placeholders
and inference alone do not add a penalty. Counts exclude SVG labels/tooltips,
script/style text, sequence code blocks, navigation and closed-detail prose from
the prose-density measure. Repeated identical reaction labels do not inflate
coverage. Optional analytical/workup branches should stay collapsed if the main
molecular walkthrough is visible; additional hidden branches alone do not penalize it.

Reports include visible/hidden steps, sequence-bearing outputs, model level and
raw signals, weak-step labels (JSON), source-review status, unread relevant-source
count and any historical molecular-state-audit finding. A blocked source review
does not automatically prevent a useful presentation correction. The optional
filter excludes explicitly blocked reviews and unavailable relevant originals,
including incomplete reviews whose overall status is still `in_progress`. Ordinary
unread material stays in the queue. A `read` entry can still describe a limited
preview: inspect its source-review scope before selecting chemistry work.

This parser recognizes our native SVG classes and ordinary HTML hidden/closed
attributes. It does not execute CSS/JavaScript or assess visual overlap, primer
correctness, chemical causality, branch coverage, exact product identity or source
truth. Legacy/image-based diagrams may be undercounted; `legacy_panels` is exposed
for inspection. A long set of cleanup steps is not better chemistry, and a low
score is not a completed human review. Keep findings in the existing bounded
review ledgers; historical `fixed` dispositions are not current pass marks.
Generated reports belong in `/tmp` or another scratch directory, not the public
index. The scorer and its tests have no effect on publication eligibility.

The JSON/TSV report also includes maximum visible diagram width and strand-prefix
columns. These advisory counters help find labels that push molecules far to the
right. They do not change the score: long biological sequences can legitimately
need horizontal scrolling. Inspect the drawing before shortening labels or splitting
a view, and retain the scientific qualifications in captions and step notes.

## Adding a protocol

1. `mkdir -p <name>/tools <name>/ref`
2. Write the reference notes first, one `.md` per source document, marking evidence as you
   go (see *Evidence marking* below). The notes are where the thinking happens; the page is
   a rendering of conclusions already reached.
3. Write `<name>/tools/<name>.py` defining the construct as a list of `Segment`s. Import
   canonical sequences from `illumina` rather than retyping them — that is the single
   biggest source of avoidable error, and it means a correction propagates everywhere.
   Give every barcode, sample index and UMI a `MolecularFeature` via `feature(...)`; never
   infer its meaning from a colour, prose name or placeholder letter. Reuse the same feature
   identity when that molecular region is copied or reverse-complemented.
4. Build a `ProtocolGraph`: declare the primary template and every used structural,
   catalytic, selection and condition input; connect them through typed steps; terminate
   every material branch as sequencing, constructed DNA, discard, QC, stored or explicitly unresolved; and
   map the reviewed source inventory to its graph targets. A sequencing terminal carries
   the final construct and sequencing plan. `require_publishable()` is the completeness
   gate; do not manually assert that an incomplete graph is documented.
   For a construct-building method, explicitly choose
   `required_output=Disposition.CONSTRUCT`, call `graph.constructed(...)`, and use
   catalogue status `construct`. The endpoint needs its molecular state, producer,
   source inventory and primary-template provenance; no sequencing plan is invented.
   A `WorkflowSection` may supply ordered graph paths for a branched assembly, but
   the renderer rejects a layout that omits a reaction or primary output.
5. Put chemistry invariants in the model and rendering functions used by the page. Add a
   self-test only for source transcription or behavior that cannot be enforced by those
   functions; do not restate model constants as checks.
6. Write `<name>/tools/build_page.py` to emit the page, or make the one protocol module
   declare a literal `PAGE_FILE` and provide `render_page()` and `selftest()`; the central
   `tools/protocol.py` command then builds and tests it. Keep a separate local self-test
   when it makes source review clearer. Keep that protocol's displayed oligos, citations,
   read layout and evidence notices in its module. Import a predecessor's molecular
   constructor only when the local sources establish inheritance of that specific
   component and version, and record that scope beside the use. Shared helper names,
   matching endpoints and missing values do not establish chemical equivalence.
7. Add `catalogue/ours.tsv` and `catalogue/properties.tsv` rows, then run
   `python3 tools/fetch_citations.py` so every defining DOI has a dated snapshot row.

Each script starts with the same three-line bootstrap:

```python
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))
```

## Illustrative examples and method metadata

`ours.tsv` records `representation` separately from status and assay facets:
`illustrative_example`, `published_instance`, `own_design`, or `unspecified`.
Legacy entries remain unspecified until reviewed; a paper citation never proves that an
invented example was used experimentally. For cloning, use the DNA-construct-assembly
facet and typed `construct` endpoint, with sequencing facets inapplicable to that scope.

An illustrative graph declares `representation="illustrative_example"` and a nonempty
`example_description` identifying invented components and limits. Shared rendering adds
the public label; the index rejects a labelled catalogue entry whose page omits it.
Invented DNA remains inferred in drawings and separate from source-backed mechanism.
Both the sequence exporter and graph extraction exclude illustrative examples from
annotation and sample-sheet reference data. Concrete source recognition sites must be
verified, or explicitly unassigned; do not invent functional sites merely to fill a map.

## Conventions

**Drawing.** Duplex ladders draw the bottom strand as the plain *complement* of the top
(not the reverse complement), written left to right and labelled `3'-…-5'`, so that paired
bases share a column. `revcomp()` exists separately, for working out primer sequences.

**Placeholders.** Barcodes, linkers and inserts are stand-ins (`AAAAAAAA`, `LLLL`,
`XXX...XXX`), never complemented as if they were bases — this is a property of the
`Segment`, never of the characters, so `AAAAAAAA` (barcode A) can never become eight
thymines. Their complements render lowercase, which keeps them visually distinct from real
bases and from a dA/dT ligation junction sitting next to them.

**Identifier semantics.** `Segment.feature` records what an identifier does independently
of how it is drawn. Its role distinguishes UMIs, cell/sample/feature/spatial/guide and
inline barcodes; its encoding says whether values are random, fixed, whitelist-backed,
combinatorial or unknown. Multipart barcodes share a group and name their parts. A
whitelist field is a stable reference, not a reason to commit the vendor's barcode file.
Read-cycle spans are computed by `seqprimers.feature_spans()` from the final construct,
primer geometry and declared run length; do not type those ranges into a second model.

**Reaction workflows.** `chemdraw.Workflow` owns the ordered molecular states of a
reaction path. `Workflow.react()` always connects the current state to the newly produced
state, and `workflow_panel()` derives the labelled SVG arrows from that chain. Protocol
pages therefore never hand-align reaction arrows or separately repeat a step's input.
Ordering-oligo lists stay as raw HTML text; `panel()` remains for non-reaction construct
views such as final libraries and sequencing-primer binding.

**Protocol completeness.** `protocol_graph.ProtocolGraph` is the authority above any one
linear drawing. It is a typed acyclic hypergraph because a reaction can consume several
inputs and produce several outputs. Topological construction prevents cycles and duplicate
producers; publication validation requires directed primary-template provenance, typed
reaction geometry, source-attributed inputs and steps, a closed source-coverage inventory,
explicit terminal disposition for every branch, and at least one validated sequencing
library. `protocol_graph_panels()` derives one visible provenance path per sequencing
output and renders every other terminal from the graph: a molecular panel if its state
is known, or an explicit absence statement if it is not. A `Workflow` maintains a
non-publishable graph during legacy migration, but generic construct-changing steps do not
satisfy the finished-page contract.
For source-supported, structurally modelled side-product classes, give each a distinct
material state; the renderer draws it automatically, as for the sci-ATAC-seq 2018
T5/T5 and T7/T7 branches.

For a necessary transition whose chemistry cannot yet be modelled, declare
`graph.react(..., StepKind.MAGIC, ..., reason="why the gap is needed")`. The step still
needs a template input, explicit products, source attribution, and reviewed source
coverage. The independent chemistry check leaves its product relation unresolved and
reports the reason as a warning; `protocol_graph_panels()` shows every warning on the
page. Use this for an acknowledged gap, not as evidence that the reaction works.

Page emphasis can be declared on graph nodes with `graph.annotate(Highlight(...))`,
`DetailView(...)`, or `SourceDiscrepancy(...)`. `lib/protocol_views.py` assembles the
page with `AnnotationSlot` markers at the intro, before/after workflow, or sequencing
section and fails if an annotated slot is omitted. A detail view normally draws the
targeted material's state; specialist views may
use a state derived from the same molecular constructor. Source discrepancies require
located conflicting claims, the model choice, supporting evidence, and remaining
uncertainty. Annotations select explanations and views; the chemistry checker still
generates validation warnings independently. `OligoSection` and `WorkflowSection`
declare routine page sections using protocol-owned segments and the graph.
`PrimerBindingSection` computes primer landing and read content from an exact graph
sequencing plan. `ReadLayoutSection` pairs that plan with source-declared run rows,
including dark-cycle recipes. `OffsetPrimerSection` displays a repeated-template primer
series under an explicit sequencing-plan limitation; it does not claim unique linear
primer sites. The source-specific rows, primers, and explanatory text remain local.

Use `relations=(MolecularRelation.CIRCLE_CLOSURE,)` or another declared molecular
relation only when the step has the corresponding molecular input and output states.
These relations are checked independently of the displayed `StepKind`; a missing state
or contradictory claim appears in the audit and page warnings.
For Tn5 with two loaded adapter species, `END_COMBINATIONS` enumerates every end pair
and checks its declared retained or waste fate against the actual downstream primer
footprints. This is a product-class check, not a yield prediction.

When sticky-end adapter ligation follows dA-tailing, use
`endprep.react_dA_tail_then_ligate()` so the ligation-ready dA-tailed molecule is a visible
state rather than being swallowed by a combined step. Use `ligation_product_scene()` for
the product: its subtle component backgrounds distinguish insert from adapter, and two
copies of the same adapter are guaranteed to share one background identity.

`Scene` rows retain molecular meaning into rendering: strands become directional boxes,
binding spans become vector brackets, and synthesis/enzyme movement becomes a vector
arrow. Comments use the proportional UI font while bases remain selectable monospaced
text. Hovering a named concrete sequence shows its model name and, for an unambiguous
region, its known length plus a Tm computed from that same `Segment` when relevant.

**Evidence marking.** Notes mark every claim 🟢 verbatim from the source · 🟡 derived or
inferred · 🔴 not published anywhere. On the page, inference is marked three ways, all
required: a standing caveat in the preamble, an `INFERRED — …` caption on each affected
step, and an `<inf>` element (dotted underline) around the bases themselves. Colour says
what a region *is*; `<inf>` says how well it is *known*. The two are orthogonal and nest
freely.

**Filling source gaps.** Prefer a supported reconstruction to a placeholder
when the evidence distinguishes it for the selected preparation. Review
the cited library and sequencing methods first, then check matching public
raw reads when they could resolve the gap. Record the accession, read subset,
method, result and scope of the inference. If raw reads are inaccessible or
uninformative, record the reason and cite the evidence supporting any
inferred model. An observed sequence interval and the inferred physical
oligo or junction have separate evidence.

**Default protocol view.** Start with a brief description of what the
method sequences. Keep the connected library workflow and the resulting
read layout visible. Include sequence-bearing reagent and product views
at the reactions where they matter. Use collapsed details for a procedural
checklist, settings, optional views and alternate material outcomes.
Keep essential uncertainty and conflicting source facts visible beside
the affected claim.

Reaction steps use a single-strand or duplex view of the tracked molecule.
A step involving multiple independent populations may show each population
in its own labelled group. Use Scene pairing for genuinely aligned strands,
and let the renderer separate independent Scene groups. This keeps reaction
companions visible without implying they anneal or share a coordinate system.


**Open questions are switches, not prose.** Where a length or structure is genuinely
uncertain, make it a module constant with both options documented
(e.g. `D_ARM_INCLUDES_CCGATCT`). Flip it, rebuild, and every diagram re-aligns — and a
check asserts what the flip should and should not change.

## Recurring chemistry

Worth reading before adding a protocol, because most new chemistries are a new front end
bolted to one of these:

- **[Tn5 tagmentation](ref/concepts/tn5-tagmentation.md)** — fragmentation and adapter
  addition in one step. The back end of SMART-seq, SPLiT-seq, ATAC-seq and most
  tagmentation-based single-cell methods. Always the same 19-bp mosaic end, the same s5/s7
  entry points, the same 9-bp gap and 72 °C fill-in, and the same rule that only the s5/s7
  heteroduplex amplifies.
- **[Template switching and the TSO](ref/concepts/template-switching.md)** — how a defined
  handle reaches the 5' end of a cDNA without ligation, and the place a UMI can be attached
  before amplification.
- **[Sequential ligation, and masking oligos](ref/concepts/small-rna-ligation.md)** — how a
  22-nt RNA with no cap, no poly(A) and no handle gets two defined ends with no polymerase
  involved: a pre-adenylated 3' adapter, an exonuclease step that destroys the leftovers so
  adapter dimers do not take over, and a 5' adapter that can only ligate to a 5'-phosphate
  (which is what excludes capped mRNA). Plus rRNA depletion by occupying an end rather than
  by pulldown.
- **[Reverse transcription, RNA vs DNA](ref/concepts/reverse-transcription.md)** — the fork
  that determines nearly everything downstream, including why UMIs belong to RNA protocols
  and not to single-cell WGS.
- **[Padlock probes and circularisation](ref/concepts/padlock-circularization.md)** —
  capture by two arms rather than one primer, and the trick of letting an exonuclease throw
  away every failure mode because only the successes are circular.

## Data policy — never check in data

**No sequencing data, count table, or downloaded archive is ever committed to this
repository.** Not a FASTQ, not a subsample, not a "small" test slice. The repo holds *code
and documentation only*; anything that came off an instrument or out of an archive lives
outside it and is reproduced on demand.

What that means in practice:

- Every external dataset gets a **download script** that fetches it from its accession, and
  that script is the artefact we keep. If a result cannot be regenerated from a script in
  this repo plus a public accession, it is not finished.
- Downloads go to `$CHEM_DATA` (default `/husky/henriksson/NGS101_papers/`),
  outside the checkout. `lib/storage.py` supplies this location to fetchers and
  source readers. Articles and their text conversions remain together in
  `sources/<slug>/`; older scattered references are under `legacy/<former-relative-path>`.
  Read and write the external paths directly; do not create local copies or links.
- Download scripts must support **subsetting** (`--max-reads`), because the real files here
  run to tens of gigabytes and almost every question can be answered on a slice.
- Scripts record what they fetched — URL, accession, byte count, md5 where the archive
  provides one — into a manifest *next to the data*, not in the repo.
- Derived tables (count matrices, fitted parameters) are also data: they go to `$CHEM_DATA`
  too. Only the script that produces them is tracked.

CRISPR-MIP analysis download scripts live in the companion `chem_crisprmip` repository. A
new analysis keeps its download tooling beside that analysis rather than in this chemistry
catalogue.

### Nor any third-party source document

Papers, vendor manuals, supplementary tables, and anything **derived from them by
extraction** — page-text dumps, figures, gel photographs, spreadsheets, SnapGene exports —
are copyrighted and not ours to redistribute, so none of it is committed either
(`*.pdf`, `*.xls(x)`, `*.doc(x)`, `*.txt`, image formats, `*.dna`). Generated HTML is
ignored for a different reason: it is output, rebuilt by the build scripts, and committing
it would bury a one-line sequence change under thousands of lines of re-aligned diagram.

This costs nothing in checkability, which is the point of the repo: **what we computed from
a source lives in the model and is pinned in the self-test**, so the derived fact is
verifiable and citable without the document. Where a value had to be transcribed, the
transcription itself is quoted once in a comment and the self-test parses that comment and
compares it to what the model derives — see `tools/atrandi.py` and its self-test.

Two conventions make this workable:

- **Every `ref/` directory has a `MANIFEST.md`** naming each file it expects, what it is,
  the exact source to re-obtain it (DOI, supplementary file name, vendor document number
  *and revision*, Addgene ID), and which checks depend on it.
- **Checks that read a third-party file skip instead of failing** when it is absent, naming
  the file and its origin (`checks.Source` / `checks.have`). A fresh clone therefore runs
  green with a loud, specific list of what it could not check — a missing source document
  is an incomplete clone, not a wrong chemistry. Build scripts, which genuinely cannot
  produce a page without their data, exit with that same message instead.

## CRISPR-MIP analysis

This repository keeps the published CRISPR-MIP chemistry and protocol schematic. GC-bias
work, dataset investigations, proposed experiments and live protocol troubleshooting live
in the companion `chem_crisprmip` repository, which may depend on this one. The dependency
never runs in the other direction: this site builds without the analysis checkout.

## A note on what the checks are for

They are regression tests, not discovery. The useful ones assert relationships that *must*
hold if the model is right — for instance, the Atrandi Read-2 layout is derived from the
segment table and then asserted against the offsets hard-coded in Bascet
(`0, 12, 24, 36`, trim `45`), which were arrived at independently from sequencing data.
When a model reproduces a number nobody fed it, that is worth locking down.

## Sequence annotation tool

`python3 build_site.py` builds `annotate.html`, `samplesheet.html` and the generated
`assets/sequence_components.json` automatically, using successfully built public
protocol pages. The JSON is ignored build output, not a second curated primer table.
Use `python3 tools/build_sequence_index.py --help` for restricted exports and coverage
reports. `python3 build_annotate.py` and `python3 build_samplesheet.py` rebuild the tool pages,
using an existing catalogue.
Serve `_site/` over HTTP so the browser can fetch its JSON asset.

The extractor reads reagent declarations, PCR primers and sequencing references;
canonical parts receive protocol associations only through exact contained matches.
It retains unknown/inferred/reference distinctions. Matching, capped protocol navigation
and sample-sheet formatting run entirely in the browser without sequence uploads.
The implementation, supported profiles and manufacturer references are documented in
[the annotation design](plans/sequence_annotation.md).

Feature checks (Node is a test runtime only; no packages to install):

```sh
python3 tools/selftest_sequence_catalogue.py
node tools/selftest_sequence_annotation.js
node tools/selftest_illumina_samplesheet.js
node tools/selftest_sequence_annotation_ui.js
node tools/selftest_samplesheet_batch.js
```

## Annealing tab

`python3 build_anneal.py` generates `anneal.html` and the ignored
`assets/anneal_python.json` from the shared model. The normal site build invokes it
and explicitly publishes the worker and JSON dependencies. Builds remain offline and
standard-library-only. No runtime binaries or third-party Python packages are installed.

The user-authorized browser exception is pinned Pyodide 314.0.7, loaded from jsDelivr
on first calculation in a module Web Worker. Sequences pass as JSON to fixed Python
operations and remain local. `lib/annealing.py` discovers candidates;
`Scene.anneal()` and `PadlockCaptureTopology` validate/render them. Do not add a parallel
JavaScript chemistry implementation. Exact pairings are geometry, not thermodynamic
folds or evidence of a successful reaction.

Run `python3 tools/selftest_annealing.py` for offline behavior and build packaging checks.
After building, `python3 tools/benchmark_anneal_browser.py --site _site` exercises the
actual page in an isolated Chrome profile, including startup failure/retry, cancellation,
linear/padlock selection, unknown backbones and SVG export. That manual browser check
needs network access to the pinned CDN and permission to bind a local test server.
The standalone `tools/build_anneal_prototype.py` remains available for testing a separately
downloaded local runtime without changing site output. See [the design and benchmark
record](plans/annealing.md) for limits and measurements.

### Parenthesized DOI suffixes

The slash-to-plus directory convention preserves other DOI punctuation, including
parentheses in older publisher identifiers. Pass paths as subprocess arguments or
quote them in shell commands, for example:
`python3 tools/protocol.py test 'soe-pcr__10.1016+0378-1119(89)90359-4'`.

### Restriction analysis tab

`python3 build_restriction.py` generates `restriction.html` and the browser's enzyme
JSON; `build_site.py` runs it automatically. The matcher, worker and UI are in
`assets/restriction_*.js`. No additional packages or browser runtime are required.
Run `node tools/selftest_restriction.js` and
`python3 tools/selftest_restriction.py`; the latter is included in the shared suite.

The checked-in reference snapshot `catalogue/restriction_enzymes.json` contains
1,088 Biopython enzyme records, derived from REBASE release 404 (2024). Its pinned
source revision, source hash, copyright and full distribution license travel with
the generated browser data. `tools/fetch_restriction_catalogue.py` deliberately
refreshes that snapshot using standard-library downloads and AST literal parsing;
ordinary builds never fetch or execute upstream code.
`python3 tools/benchmark_restriction_browser.py --site _site` runs the opt-in real
Chrome checks for filters, circular sites, SVG/TSV exports, failure/retry and cancellation
without installing packages. It needs permission to bind a localhost server.
A different upstream revision
requires updating the pinned revision and expected source hash together.

`catalogue/restriction_methylation.tsv` holds a separate small set of locally curated
factual annotations with exact named-enzyme identity, primary URLs and inspection
date. Current coverage is 36 enzymes; other entries remain unknown, including product
variants without their own annotation. Add verified rows rather than inferring
sensitivity from a motif, an isoschizomer or a different reagent formulation.
The tab filters sensitivity independently from actual-sequence CpG/Dam/Dcm overlaps;
it does not apply methylation occupancy or predict experimental digestion.

### Primer Tm tab

`python3 build_tm.py` builds `tm.html`. The shared navigation and normal site build
include it. `assets/primer_tm.js` exports the reusable DNA/DNA calculation model;
`assets/primer_tm_ui.js` supplies the form and TSV export. Thermodynamic constants
come from `chemdraw.tm_model_parameters()` and are embedded offline in the page.
No calculator API, runtime package or network source is needed during a build/run.

Start with the source-qualified KAPA HiFi HotStart ReadyMix PCR Kit preset in
`build_tm.model_data()`. Keep disclosed concentrations distinct from assumed
monovalent salt; preserve per-nucleotide versus total-dNTP units. Do not transfer
this preset to KAPA Fidelity/GC or Library Amplification formulations. The model
requires explicit target concentration; this page uses a trace-template assumption.
Roche's Ta guidance is separate from calculated Tm, with no fitted Ta offset.

Checks: `node tools/selftest_primer_tm.js` (numerical reference examples and API
behaviour), `python3 tools/selftest_primer_tm.py` (offline page/preset export; also
included by the shared suite), and optionally
`python3 tools/benchmark_primer_tm_browser.py --site _site --screenshot /tmp/tm.png`
(actual Chrome form, tails, units, export and mobile-layout checks).

### Protocol relationships

`catalogue/protocol_lineage.json` records curated directed relationships using
`ours.tsv` directory IDs. Each edge needs `parent`, `child`, `relation`
(`derived_from` or `adapted_component`), `basis` (`documented` or `inferred`),
`scope`, identified HTTPS evidence URLs and exact `locator`s, `rationale`,
`limits`, and a `reviewed` date. Read the original before calling inheritance
documented; design comparisons may be recorded as inferred with explicit limits.
When reading a new protocol, record explicit method-development or component
links alongside its source notes and propose registry edges. Shared primers can
suggest a relationship to investigate; the computed similarity layer alone never
establishes descent. Keep component inheritance narrower than whole-method ancestry
when appropriate.
Multiple parents are supported. Unknown IDs, duplicate endpoint pairs, self-links
and cycles fail validation. A relation may be curated while an endpoint remains
notes-only; it is withheld publicly until both endpoints are eligible.

`python3 build_lineage.py` builds `lineage.html` and the ignored generated
`assets/protocol_lineage.json`. The normal site build runs it after sequence
component export with the same successful-public-page eligibility and inserts
local SVG graphs during assembly. The Relationships tab's independent similarity
layer uses `assets/sequence_components.json`; it is a coverage-dependent sequence
heuristic, never an ancestry assertion or authority for molecular declarations.
See `lib/protocol_lineage.py` and the decision in `DESIGN.md` for the exact metric.

Run `python3 tools/selftest_protocol_lineage.py` (also in the shared suite).
Optional real Chrome checks need a localhost server:
`python3 tools/benchmark_protocol_lineage_browser.py --site _site --screenshot /tmp/lineage.png`.
These cover evidence filters, multi-parent focus, local/full links, zoom/pan,
SVG export, failed data loading and mobile layout without installing packages.


## Reusing an upstream library or cDNA intermediate

Use `lib/protocol_handoff.py`, not a lineage edge or a guessed constructor import.
The producing owner calls `export_material(graph, name, material, protocol=..., version=...,
page=..., source=..., limitation=...)` after declaring a source-qualified produced state.
`graph.exports` is machine-readable. A component that intentionally stops before NGS
may use `required_output=Disposition.STORED`; it must still have a real producer,
primary provenance, terminal accounting and explicit source coverage. Optional
`ADDITIONAL_MATERIAL_EXPORTS` exposes separately versioned component graphs from the
same owner; Visium uses it for the exact older RevA intermediate beside its RevF page.

The consumer calls `import_material` with expected protocol/revision, local handoff
evidence, phase requirements and fixed `required_sites` when known. It receives a
copy of the real source declaration; feature meaning and inference are retained.
Draw or transform that imported state rather than hand-building a matching endpoint.
Keep aliquoting/pooling physical operations in the consumer. Import compatibility
checks do not prove amplification, recovery or an entire native reaction history.

If the source names an upstream method but not an established component/version,
`declare_input_origin` records a visible source-named link without state inheritance.
This must remain visibly unvalidated until exact compatibility is established.
Renderers show both import kinds automatically; export anchors link to the actual
intermediate, not a fragmented/indexed final library that happens to share handles.

Run `python3 tools/audit_protocol_inputs.py` after handoff changes. Its inventory is
maintainer-facing and deliberately contains uncurated text-selected candidates;
reagents, controls, pools and biological libraries must not be mistaken for NGS inputs.
Run `python3 tools/selftest_handoffs.py` or the integrated `tools/selftest.py`, plus the
affected protocol/source-transcription suites and the full site/link check.

If the cited producer has no public model, `declare_input_origin` can instead take
`title=...` and `url=...` (an HTTPS original), with no `protocol`/`page`. This keeps
an explicit input-stage/source link without inventing a producer node or importing
chemistry. R2C2 uses this for Tn5Prime cDNA before tagmentation. Replace it with a
source-qualified local intermediate only after that owner and version are modelled.
`python3 tools/audit_protocol_inputs.py --notes` separately inventories literal
input calls in notes/draft modules without executing incomplete graphs. Its separate
snapshot is not complete graph coverage; indirect/nonliteral calls remain outside it.

The completed finite input-role round is recorded in
`catalogue/curation_rounds/2026-11-02-full-protocol-input-ledger.json`. It covers both
snapshots and manually accounts for public assays without a unique graph. Each
candidate has a disposition, inspected originals/version scope, limits and actual
source/model deferrals. Re-run `python3 tools/check_protocol_input_ledger.py` after
refreshing the snapshots; it rejects missing, duplicate or unfinished review rows.
This is review accounting, not chemical validation or a missing-information audit.
Required fixed-site checks treat inferred segments as barriers as well as unknown
windows; a guessed sequence cannot establish known molecular compatibility.

### Auditing ancestry coverage and suggesting earlier methods

`lib/protocol_ancestry.py` provides `ancestry_audit()` and
`protocols_without_predecessors()`. Counts use the full internal registry, including
parents withheld from the public viewer. Guessed links are not counted as established
predecessors by default. `catalogue/protocol_ancestry_reviews.json` stores separate
review and formal-attribution outcomes, source identities/locations, actual blockers,
external predecessors, and likely-predecessor assessments. `cannot_formally_assign`
does not mean independent invention. Documented component ancestry is narrower than
whole-method descent. Existing curated records are labelled as prior curation,
not falsely presented as a fresh source read.

```sh
python3 tools/audit_protocol_ancestry.py                         # no internal predecessor
python3 tools/audit_protocol_ancestry.py --public --summary
python3 tools/audit_protocol_ancestry.py --filter unreviewed
python3 tools/audit_protocol_ancestry.py --filter blocked
python3 tools/audit_protocol_ancestry.py --filter external
python3 tools/audit_protocol_ancestry.py --filter cannot-assign
python3 tools/audit_protocol_ancestry.py --filter guessed
python3 tools/audit_protocol_ancestry.py --filter inferred
python3 tools/audit_protocol_ancestry.py --filter no-formal-parent --format json
python3 tools/audit_protocol_ancestry.py --filter all --check-reviewed
python3 tools/suggest_protocol_ancestors.py smart-seq3__10.1038+s41587-020-0497-0
python3 tools/selftest_protocol_ancestry.py
```

An internal relationship remains in `catalogue/protocol_lineage.json`. Its `basis`
may additionally be `guessed`: a weaker earlier chemistry analogue, explicitly not
established descent. These and external predecessor records require original evidence,
scope, rationale and limits as before. Guesses also need `chronology` with integer
`parent_year`, `child_year` and inspected date `locator`; same-year ordering needs
ISO `parent_date` and `child_date`. External records use `title` and original `url`
in place of internal endpoint IDs. A supported inference or guessed-candidate outcome
must have its corresponding typed relationship, not just a prose claim.

`protocol_ancestry_similarity.rank_candidates()` uses IDF-weighted Jaccard in curated
chemistry facets (75%) and exact non-inferred sequence components (25%). It ranks by
the lower bound and reports upper bounds for unknown channels. Cached metadata years
restrict candidates to earlier papers; missing dates and same-year order are unknown,
not guessed. Unknown/unassigned facets, universal features and invented molecular sequences
do not supply positive evidence. A known published method represented by an
illustrative diagram may be considered as the original method, explicitly labelled
`method_concept_only`; its invented sequences are excluded. Registry ancestry
refers to the cited method, not the invented experimental instance. Public graph
eligibility still excludes illustrative pages. Similarity is discovery only; verify dates,
source identity and relevant chemistry before recording any ancestry hypothesis.

The suggestion CLI can also take `--source /external/path/selected-original.txt`
after manifest/version verification and the mandatory primer scan. Its separate
`cited_protocols` list contains exact defining-DOI source-line pointers; a citation
is not itself ancestry. Only metadata rows matching each protocol's defining DOI
supply years: grouped bibliography rows for other cited methods cannot overwrite
that date. Conflicting or missing dates remain unknown. Keep user-upload receipt
provenance separately from the original's stable identity URL when necessary.
