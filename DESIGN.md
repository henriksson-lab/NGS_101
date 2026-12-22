# Design decisions

This file records project-level choices that should remain visible and reviewable. It is
not a protocol reference and does not establish scientific facts. Dates record when a
decision was adopted; revise entries when the project changes direction rather than
letting implementation conventions become accidental policy.


## 2026-12-03 — Follow delegated methods before closing a protocol audit

A paper can specify a reaction by directing readers to another original.
The audit follows that instruction to the applicable paper, supplement,
protocol revision, or kit manual, and records the relevant sections and
any exceptions stated by the defining source. When the original is
inaccessible or leaves another procedural reference to follow, the
affected step stays open. Source caps govern the work in each round.
A finished schematic relies on inspected procedural sources for the route
it displays. Background citations and method ancestry are evaluated
according to their stated scope.

Public-read analysis starts only after the applicable cited NGS methods
have been checked in their original sources and the review is recorded.
If a relevant original is inaccessible, the analysis stays pending.
When the reviewed sources leave a sequence or junction unresolved, check
the matching public sequencing deposit. Use a bounded read sample where
the run and read layout are applicable, and record a reproducible result
or a concrete access or coverage limit. A motif observed in reads supports
only the interval those reads cover.


## 2026-12-03 — Validate declared overlap-extension products before publication

A published graph that claims an overlap-extension product declares that product
independently of its producing step. The producer must separately account for
extension and its two molecular contributors. A known local overlap requires an
annealed pair that preserves the contributors and a derived strand that retains
the overlap once and preserves identifier positions. Symbolic flanks may surround
the exact paired interval. A source-limited join still declares the contributors
and explains the unresolved pairing geometry. The distinction applies within a
single reaction as well as across separately handled preparations. An extension can
carry an explicit `InputRole.NUCLEOTIDES` input. The graph tracks that supply
without treating it as another DNA strand contributing an overlap.

The gate applies to overlap-extension product claims and the overlap-extension
relation. It does not impose overlap geometry on ordinary PCR, ligation, or
other polymerase extensions.

## 2026-11-16 — Visible molecular steps are the presentation standard

A protocol page should primarily explain the preparation through connected,
visible molecular steps: incoming substrate, reagent/primer role, reaction change,
retained identifiers and final molecule/read direction. Long prose, a final-library
panel alone, a process graph of unnamed mixtures or a workflow hidden in closed
details does not establish that standard. Source-supported region-level diagrams
are useful when exact molecules remain unresolved; never invent binding sites,
sequences or biochemical transitions to improve presentation or an audit score.

`tools/audit_protocol_presentation.py` ranks rendered pages for review using native
diagram semantics, visible versus collapsed steps, strand/sequence coverage,
prose density and bounded contributions from declared model gaps. It runs offline,
without importing protocol models, building pages, fetching sources or using an
LLM. Scores identify inspection candidates, not quality grades, source-absence
findings, molecular validation or permission to publish. Zero score is not approval.
Inference and variable barcode/insert regions are not faults by themselves.

Build gaps and source-review blockers are reported separately. The historical
`molecular_state_audit.tsv` remains a work queue, not current visual certification.
Presentation scores do not change chemistry completeness, source-review outcomes
or public catalogue eligibility. The presentation score remains advisory. Published schematics must display
a fixed sequence of at least three consecutive known bases on one displayed
strand in the input or output of a visible reaction step. This minimum admits
intact short recognition motifs and excludes dispersed bases, isolated end
symbols and two-base cleavage fragments. The presentation audit also reports
a six-base diagnostic for prioritizing richer sequence coverage.
Rendered placeholder segments break the sequence run even when their display
letters resemble a concrete nucleotide sequence.
The public index and search list only schematics that pass. A catalogue
entry can be marked `disabled` while a known issue is being repaired.
The normal site build skips its diagram builder and omits the entry from
navigation, search, counts and sequence tools. Maintainers retain the entry
and source notes. With explicit user approval, add a disabled protocol to
`DIRECT_PREVIEWS` in `build_site.py` to serve its marked preview and main
research note at their direct URLs with a `noindex` directive.
Direct previews must show a visible production reaction and at least three
consecutive known bases in every visible production reaction output.
Sequencing schematics must show concrete sequence at both termini of the
library in the open readout, with matching termini in the open production
workflow. The checker requires at least three consecutive known bases at
each end of one displayed strand. The production drawing must carry the
entire contiguous stretch of known bases shown at each readout end. A
shorter readout can show a supported part of the production arm. When the
read table refers directly to
the final workflow drawing, that drawing supplies both ends. A graph-derived
workflow can supply ends at its declared sequencing endpoint or at the same
retained molecular state before handling such as dilution or pooling. A
separate preparation can support the reaction that uses its product. Each
visible graph-derived sequencing endpoint needs boundaries appropriate to
its topology. When the readout shows separate molecular diagrams, each
declared endpoint must have matching boundaries in a readout diagram.
Schematic role
labels, sequencing-primer strands, and closed candidates cannot satisfy the
check. When a linear diagram identifies the strands that enter sequencing,
each identified strand must carry both ends. A companion strand cannot
supply boundaries for an identified strand. This also applies when that strand
shares a view with a circle, hairpin or repeat template. Source-backed inferred ends
may qualify. For a closed dumbbell, the check compares
both displayed hairpin junctions with the retained closed product. For an
explicitly drawn single-strand circle, it compares the bases on both sides
of the ligation seam with the retained circular product. Both closed
checks use the depicted topology. On a displayed repeat template, the edges
of the illustrated copies cannot serve as read boundaries. The source must
establish which positions within a repeat the readout interrogates.
Each retained repeat strand in a declared sequencing endpoint needs a
matching internal window in the readout.
An extension read pairs a concrete primer at the displayed site and marks
source-defined positions from that primer end. The verifier checks the visible
primer's bases and aligned contact on that repeat strand. A documented acquisition can
skip internal positions, with each called interval shown separately. An optical
dinucleotide read records the consecutive overlapping pairs established by the
source in template order. The pairs must cover a concrete internal interval
marked on both the readout and its retained production product. The verifier
matches these windows to their open production outputs. For each visible
repeat endpoint with a declared primer contact and read span, the readout
must match the internal sequence, the primer-to-read boundary and the
direction along the template, including any skipped positions. A declared
production contact needs a visible primer in register. A linear view,
hidden bases, or a range reaching a drawing edge cannot supply that
evidence.
For a typed tagmentation step, a single displayed strand with a canonical
Nextera transfer arm followed by insert DNA requires an explicit description
of its partial scope. A drawn canonical duplex with both short mosaic-end
partners must satisfy the antiparallel pairing and nine-base-gap checks.

## 2026-11-04 — Share reaction trajectories between definitions and animations

The standard-library nucleotide/connectivity engine lives in
`lib/nucleotide_simulator.py`; the historical animation import re-exports it.
A protocol may own a source-scoped selected-reaction trajectory and expose its
snapshots to both the step-by-step graph and native presentation renderer. The
engine receives explicit substrates, end chemistry, enzyme capabilities and
conditions. It does not receive a desired product or infer source biology.

Splinkerette PCR exercises same-strand folding, asymmetric one-strand ligation
and primer sites created by prior copying. Declared folds are checked pairing
constraints, not free-energy predictions or universal priming blocks. Linear
sequence maps use checked Scene placement; a separate FoldLayout shows the
hairpin conformation. Synthetic template DNA remains labelled as illustrative.
Other restriction fragments and earlier PCR strands remain in the inventory.
Moving them out of the movie viewport does not imply physical removal.

Stock reagents enter movies through explicit intact-reagent operations. Chemistry
state is unchanged during shot transitions; only coordinates interpolate.
Native rendering dependencies remain optional and outside ordinary site builds.

## 2026-11-02 — Record ancestry review outcomes and weaker chemistry analogues

A missing parent link is a curation state, never proof of independent origin.
`catalogue/protocol_ancestry_reviews.json` records per-protocol review status,
formal attribution, actual source blockers, external predecessors and assessment
of the most likely earlier design. A bounded source pass may explicitly say that
it cannot formally assign an ancestor. This is not a publication-wide absence
claim. It must separately record a supported inference, a weaker guessed earlier
analogue, an unsuccessful candidate assessment, or a source blocker.

Relationship evidence has three levels: `documented` for source attribution,
`inferred` for a reasoned likely relationship, and `guessed` for a weaker earlier
chemistry analogue. Guesses require located design evidence, explicit limits and
verified earlier publication ordering; they never satisfy formal attribution.
Similarity helpers rank chemistry facets and exact known sequence components,
with common features downweighted and unknown coverage explicit. Scores generate
review candidates; they never automatically create any of these relationships.

External predecessors remain distinct from registered protocol identities and
molecular producers. The public graph may show an external original as a labelled
source-linked node for an eligible child; private endpoints remain withheld.
Guessed relationships have their own optional filter and dotted-gray rendering.
Neither an edge, a review state nor a similarity score supplies chemistry to a
protocol. A formal component attribution is scoped, not whole-protocol identity. A registered defining-publication identity may represent the original method even when its molecular diagram is illustrative: registry edges then refer to that cited method, never the invented example instance. Public eligibility stays unchanged; illustrative pages are still excluded from the graph, and invented sequences do not contribute to candidate similarity.

## 2026-11-01 — Link preparations through versioned molecular intermediates

**Decision.** A source-owned graph may export a named produced molecular intermediate,
including one consumed later in its own route. An intermediate-only component graph
uses `required_output=Disposition.STORED`, with an actual produced molecular terminal,
primary-template provenance and source coverage. This is distinct from an NGS endpoint;
a stored intermediate never satisfies a sequencing or constructed-DNA requirement.

A downstream `import_material` receives the actual exported state, identifier features,
uncertainty and chemical declaration. It requires the source protocol and revision,
positive local evidence for the handoff and explicit stage/primer-site requirements.
Mutation, changed exports, mismatched revisions/stages and dependency cycles fail.
Exports describe reusable molecular declarations, not extra physical aliquots or a
proof that either protocol's biochemical reactions have been validated.

Source-named input links are a separate weaker declaration. Use them when a paper
identifies an upstream preparation but exact historical compatibility remains open.
They render the link and its limitation without importing or completing the molecule.
Method ancestry and shared-primer similarity do not establish a material handoff.

**First application.** Engblom Spatial VDJ cites VisiumCG000239RevA. Its pre-fragmentation
cDNA and PN2000089 primers come from a separately read RevA component on the Visium
page. The page's default RevF indexed library is not substituted. GoT, RAGE-Seq and
MAESTER receive source-named Chromium links with their remaining version/geometry
limits. `tools/audit_protocol_inputs.py` inventories public declarations and explicit
links; its text-selected candidates are a review queue, not source evidence.

## 2026-10-21 — Construct assembly has its own typed endpoint

**Decision.** A protocol graph defaults to a sequencing output. A construct-building
protocol must explicitly request a constructed-DNA output and identify that terminal.
That terminal requires a molecular state, a producer, contributing primary-template
provenance and source coverage. Stored intermediates, QC and waste cannot satisfy it.
Existing sequencing graphs retain their sequencing requirement and read-plan checks.

Construct pages use catalogue status `construct`, rather than inventing a sequencing
library or using an assay status to bypass graph validation. The graph renderer supplies
their completion/output markers only after validation; the index and site build require
both markers. Finder properties describe construct assembly, with sequencing facets
explicitly inapplicable for the declared scope.

The cohesive-assembly checker compares explicitly supplied fragment states, their
declared circular order, complementary ends with explicit compatible 5′/3′ polarity,
and the product sequence with each
fusion retained once. It does not predict restriction digests, alternative products,
clone identity, assembly efficiency or experimental coverage. Source-specific part
choices, fusion vocabularies and reaction order remain in protocol modules.

## 2026-10-21 — Keep unreviewed discovery facets explicit on notes

**Decision.** A newly registered notes entry may use the `pending_source_review`
property profile. Its `not yet curated` values describe unfinished metadata review,
not a claim that a source lacks the information. Source-supported facets may replace
them individually. The property loader rejects any such value for a schematic
status; unknown partitioning does not default to bulk.

Local page generation does not promote a notes/draft entry. The public index,
site assembly and sequence-tool eligibility all require a finished catalogue status
(`documented`, `assay` or `construct`). A valid graph or an existing HTML file alone
cannot publish unfinished source curation.

**Why.** Adding construct-building methods exposed the risk of assigning an Illumina
library profile merely to register their source notes. Source review must establish
their actual assembly and readout before the finder describes them as known chemistry.

## 2026-10-16 — Published versions take precedence over preprints

**Decision.** When a protocol has a published paper, curate from the published
article and its associated supplements. These supersede the preprint and its
supplements. Do not merge recipes across versions, use a preprint to overrule a
published value, or present an ordinary preprint-to-publication change as a
published-source discrepancy or unresolved conflict.

Preprints are normally excluded from active protocol evidence and the primary
curation pass. Retaining a downloaded copy does not make it an authority. Consult
one only for a specific necessary detail omitted from the published material or
an explicitly requested historical variant. Record why this exception is needed,
verify that the detail remains applicable, label its provenance and uncertainty,
and keep it subordinate to the published protocol. If applicability is unclear,
leave the detail unresolved. Preserve historical review records without promoting
them into current evidence. The two-reader absence gate checks the identity and
supersession of an excluded preprint; it does not require two full readings of
superseded chemistry. A conflict within the published article, supplements,
or applicable authoritative vendor originals must still be documented.

**Why.** Revision differences are expected. Treating superseded preprints as
coequal sources creates artificial conflicts and distracts from the published
protocol.

## 2026-10-16 — Curate in capped breadth-first rounds

**Decision.** A curation round names its protocols before reading and processes
the defining originals and chemistry supplements across that batch before
following references. The initial round covers 20 protocols outside the recently
revisited batches. Investigation is capped at 10 minutes and three original
documents per protocol. This is a search cap; already justified corrections must
still be left consistent and checked.

Record the exact inspected sections, positive findings, corrections and named
deferred questions in the round ledger and protocol review. An uninspected
supplement stays uninspected. A source unavailable within the cap stays unresolved.
Move to the next protocol instead of building a new fetcher, recursively following
references or starting an architectural migration. A later follow-up round may
inspect directly linked documents at depth one; do not follow their references.
Do not revisit the previous heavily studied protocols within this round.

The existing two-reader and linked-source gate still applies to confirmed absence.
A completed capped pass means only that its stated source scope was inspected;
it does not establish a complete protocol review or convert a deferred question
into published absence.

**Why.** Recursive source discovery kept expanding individual reviews while much
of the catalogue waited. Bounded breadth-first passes surface straightforward
source-backed corrections across more protocols before deeper investigations.

## 2026-10-16 — Store downloaded originals outside the checkout

**Decision.** Articles, supplements, text conversions and other untracked large
files live under `/husky/henriksson/NGS101_papers/`. Source bundles retain
`sources/<slug>/` and their manifests; extracted text stays beside its original.
`CHEM_DATA` can explicitly select a different storage root. Source tools and readers
use `lib/storage.py` directly, without repository-local copies, fallback paths or
compatibility links. Scattered older references retain their original relative
layout under the external root's `legacy/` directory. Their provenance remains in
the checked-in reference manifests.

**Why.** The checkout's filesystem filled with downloaded documents and datasets.
Keeping reads and writes at one external location avoids duplicate collections
and makes the source location explicit. The migration preserves document content
and does not supply any source-reading or chemistry-validation evidence.

## 2026-10-16 — Protocol declarations own their chemistry

**Decision.** Decouple shared protocol recipes across chemistries. Each protocol
owns its oligos, assembled library, reaction choices, conditions, read layout,
variant selection and evidence boundaries. Repeating a small declaration is
preferable to inheriting a source-specific assumption implicitly. Reusing a
canonical sequence does not establish that a protocol uses it; that assignment
needs its own local source justification.

Shared code may operate on explicitly supplied molecules, compute transformations,
validate claims and render declarations. It must not choose a protocol's reagents,
sequence handles or readout by default, or turn undeclared model data into a claim
of published absence. Similarities between independently declared protocols can be
identified by analyzing their graphs and molecular operations.

A helper's name or family membership is not evidence that two reactions are equal.
Reusing an operation does not establish equal substrates, end chemistry, enzyme
behavior, products or experimental conditions. Those choices and their evidence
remain local, even when two declarations currently have identical values. A
similarity report compares declared components and identifies its scope; it must
not feed inferred equivalence back into either protocol's construction.
An explicit parameter list is insufficient if the helper still fills omitted values
with source-specific chemistry. Unknown values stay unknown. Shared validators may
establish the declared molecular relation, but may not supply a different protocol's
missing state to make that relation pass. Verified predecessor reuse records the
specific component and source/version locally; it does not inherit the whole recipe.

Use the following boundary when reviewing a helper, regardless of its directory,
name, or whether it is a pure function:

| Choice | Owner |
|---|---|
| Oligo identity, modifications, index length and identifier meaning | Protocol declaration, with local source support |
| Enzyme, conditions, reaction order and branch selection | Protocol declaration |
| Expected products, off-products and their experimental or computational fates | Protocol declaration; distinguish physical removal from later filtering |
| Evidence, inference and missing-information conclusions | Protocol declaration and source review |
| Complement, supplied-strand pairing, primer-site location and declared junction compatibility | Shared computation or validator, with explicit inputs and stated scope |
| Similarity between protocols | Analysis of their independent declarations, stating what was compared and what remains unknown |

A helper is neutral only within its stated molecular contract. Making every
parameter explicit does not justify assuming that an enzyme produces a proposed
state, that a paired sequence is the preferred fold, or that a plausible
off-product is observed experimentally. Shared analysis can derive a candidate or
check a narrow relation; its result retains that scope and uncertainty. It cannot
silently add the candidate to a protocol as a source-established product.
Unknown values in two declarations are not evidence of equality. A common final
sequence likewise does not establish the same preparation route or read recipe.
Creating graph nodes does not establish that they were reviewed against a source.
Source-coverage mappings belong in the protocol declaration; a shared recipe must
not populate reviewed identifiers merely because it created those nodes.

**Why.** The source audit found a shared 10x endpoint recipe imposing a Nextera
Read 1 handle on gene-expression libraries whose guide specifies TruSeq, and
single-index geometry on variants using dual indexes. Such endpoints can be
internally consistent and still contradict the protocol's original source.
Sharing a recipe can therefore create an unintended extrapolation.

**Migration.** Apply this boundary across chemistries, using the inventory in
`catalogue/chemistry_decoupling.tsv`. Move sole-owner recipes to their protocol;
for recipes shared by several protocols, check each caller against its own sources
while moving source choices into its declaration. Retain neutral molecular
operations and validators. Ownership changes that preserve a declaration do not
verify its chemistry; the repository-wide migration remains open until its callers
and remaining implicit choices are reviewed.

## 2026-10-16 — Distinguish source identity from unassigned model data

**Decision.** A source checklist names identified original documents, repositories
or files. Desired component specifications and unassigned experimental values are
questions to investigate, rather than proof that an unavailable disclosure document
exists. A genuinely cited source with unresolved identity remains an open source
obligation. Moving a question out of the document inventory never establishes
publication absence or supplies either independent reading pass.
An explicitly cited revision is part of that source's identity. Retrieval must
preserve it and verify the returned document before following its attachments;
the latest export is not proof of what an earlier revision disclosed.

**Why.** The audit found an Atrandi manual revision label appearing only in a prior
review record, and other rows describing desired reagent internals without identifying
an original document. Conversely, retrieved manuals and publisher figures contained
positive sequence information missed by those broad gap labels. Keeping document
identity, model coverage and source absence separate prevents both false blockers
and premature missing-information acceptance. The identity queue records questions;
source-specific inspection must resolve them.

## 2026-10-15 — Double-check sources before accepting missing information

**Decision.** Audit every protocol, including pages with no visible uncertainty.
For each, keep a source checklist that covers the defining article, supplements,
detailed protocols, relevant vendor documents and predecessor methods, plus
chemistry-relevant material linked from them. A missing-information conclusion is
accepted only after two independent reviews of the original sources and linked
material. Each review records the source locations examined and its findings. The
checklist explicitly says whether every linked item was opened, unavailable, or
irrelevant, with a reason. An inaccessible relevant source or an unexamined link
leaves the conclusion blocked. A scraper hit or an old ledger row does not count
as either source check. Pages that assert confirmed absence display the checked
source scope and linked-information disposition.

**Why.** Butt-seq's printed blocked RNA starter was missed despite being in both
the article Methods and supplement. Initial cross-protocol review also found
that some old conclusions cited documents absent from the local source bundle
and that an author-linked protocol supplied sequences previously called
undisclosed. A second independent reading and an explicit link check make the
evidence boundary reviewable.

## 2026-10-15 — Permit one-module protocol pages

**Decision.** A protocol module may declare a literal `PAGE_FILE` and expose
`protocol_graph()`, `render_page()` and `selftest()`. The central `tools/protocol.py`
command builds and tests it; site, index and catalogue discovery accept this alongside
existing local `build_page.py` and `selftest.py` scripts. A protocol with substantial
source checks may retain a separate self-test. Only the local protocol module chooses
its source-specific reaction graph and page emphasis.

**Why.** SMART-seq2, sci-ATAC-seq 2018 and FISSEQ produced byte-identical pages after
their local build and test wrappers were removed. Their separate checks were small
enough to keep as `selftest()` functions. The central command removes repetitive entry
points without relocating source choices into shared code. SMART-seq2 and sci-ATAC-seq
2018 subsequently moved their source-specific oligo lists, citations and read layout
into their own modules. They may still reuse predecessor molecular constructors; their
published pages no longer call a predecessor's page renderer.

**Review when.** Apply the layout to a protocol with a much larger page or source-test
suite before making it the default. Split a module when separate code makes its evidence
boundary easier to review; minimizing file count is not itself a chemistry invariant.

## 2026-10-15 — Put source discrepancies on every affected public protocol page

**Decision.** If two authoritative publications disagree, or a source appears
internally wrong about a sequence, length, reagent name or reaction, each affected
public protocol page states the exact source locations and conflicting claims, the
value chosen for the model, the evidence for that choice and its remaining
uncertainty. A detailed research note may hold the full comparison, but a link to
that note alone does not make the discrepancy visible on the schematic. A derived
protocol that inherits the disputed component needs its own page notice.

**Why.** A reader may use the schematic without opening maintainer notes. A quiet
correction would make the diagram look more certain than the source warrants. The
notice lets the reader distinguish a verified correction, an alternate published
variant and an unresolved conflict. Errors introduced by this repository are fixed
and described as model corrections, never attributed to the publication.

**Review when.** Recheck the notice when a correction, original supplement or vendor
revision becomes available; update every affected page and the local model together.

## 2026-10-15 — Attach page emphasis to graph nodes

**Decision.** A protocol may attach typed `Highlight`, `DetailView`, and
`SourceDiscrepancy` annotations to existing step or material IDs. A detail view uses the
target material's drawing state by default; an explicit view may use a state derived
from the same molecular constructor, such as FISSEQ's circular topology or its
sequencing-primer scene. Four simple page slots place annotations without making
reaction order or chemical truth depend on display order. The shared renderer escapes
annotation text and labels every rendered item with its graph target. Page assembly fails
if any declared annotation slot was omitted or repeated.

The graph remains the authority for inputs, outputs, reactions, terminal fates and
sequencing plans. Validation warnings come from the chemistry checker and cannot be
suppressed or promoted by an annotation. A source discrepancy records both located
claims, the chosen model, its supporting evidence and remaining uncertainty; the
public page renders those fields together.

**Why.** The sci-ATAC-seq 2018 Tn5 branch, SMART-seq2 TSO disagreement and FISSEQ
circle/rolony views need different emphasis, but each already has a stable graph target.
Keeping the emphasis beside that target removes protocol-name decisions from page
renderers while preserving specialist molecular drawings. A page can increasingly be
assembled from graph data and a short list of selected views. `OligoSection` and
`WorkflowSection` are presentation declarations: the former receives protocol-owned
segment constructors and the latter renders the existing graph. They add no chemical
claim or source authority.

The sequencing views use graph-linked declarations. `SequencingReadout` combines
the final library, visible primer contacts and the run table, including an optional
source-declared cycle recipe. `PrimerBindingSection` supports older detailed
primer tables. `OffsetPrimerSection` shows FISSEQ's five primers on repeated rolony
units and requires an explicit sequencing-plan limitation.
These views check that they target a declared plan, but only molecular states and the
independent chemistry checker can establish a reaction or binding claim.

**Review when.** Try a dense protocol such as Small-seq before adding more annotation
kinds or page slots. If detailed figures require a second hand-entered molecular state,
improve the graph's state model first. Do not treat annotations as evidence or a
replacement for independently reviewed source coverage.

## 2026-10-15 — Check narrow chemistry claims from existing declarations

**Decision.** Keep protocol declarations as ordinary Python objects. Analyze each
`ProtocolGraph` in a separate, small checker (`lib/chemistry_validation.py`); do not
introduce a protocol DSL or treat a publishable graph as a biochemical proof. A material
may supply `chemical_state` when its `state` is a rendering view that has lost molecular
identity, as with FISSEQ's circle rows. The chemical state must come from the same
molecular constructor as the drawing, not from a second hand-typed sequence.

The checker reports *scoped claims*, each established, conditional, unresolved, or
contradictory. Its initial kernel rechecks paired columns and exact PCR primer sites,
preservation of strand order on circle closure and non-sequence-changing operations,
rolling-circle repeat derivation, restriction-end fill and contact-junction sequence,
and a declared hairpin stem. An IUPAC or placeholder pairing is conditional because
existence of a compatible assignment is weaker than a known exact duplex. A checked
stem does not establish that it is the preferred thermodynamic fold. A checked primer
site does not establish the resulting PCR product. Unmodelled input-to-output
transitions are explicitly unresolved; the checker must not upgrade them because a
step has the right roles or a page draws a plausible product.

Source fidelity remains a separate obligation: this checker does not verify that a
paper stated a sequence, modification, reaction order, concentration, yield, or
temperature. The source-text oligo guard and human reading continue to cover that
boundary. Chemistry claims are currently an audit, not a publication gate; coverage
is too sparse for a green summary to imply that a protocol has been proved.

An explicitly unmodelled transition may use `StepKind.MAGIC` with a required reason
explaining why the gap is needed. Its input and output still belong to the provenance
graph and source-reviewed scope. The chemistry checker leaves its transition unresolved
and emits a warning; the audit and graph page render every such warning. Warnings do
not establish that the proposed product follows from its inputs.

The displayed `StepKind` is an operation label and a graph-shape contract. A transition
claims a molecular check only by declaring one or more `MolecularRelation` values on
the step, backed by molecular input/output states. The initial relation set covers
circle closure, restriction-end fill, rolling-circle copying, derived contact junctions,
hairpin stem pairing, and strand-order preservation. The exact PCR product relation checks that the
amplicon retains identifier annotations at the positions supplied by the two
primers and the copied template interval. PCR geometry, drawn pairing,
restriction-cut coordinates, and rendered/chemical-state agreement are already typed
declarations and are checked directly. A missing state leaves its declared relation
unresolved and visible as a warning; a contradiction is also shown. A successful local
relation never establishes an entire named reaction.

Two-ended adapter reactions may also declare `END_COMBINATIONS`. A loaded-end pool
supplies the source-backed adapter sequences. The step assigns every unordered end
pair to an output and declares its eligibility for the actual downstream two-primer
library. The checker verifies exact 3′ primer footprints, complete non-overlapping
assignment, and a template path to PCR for each eligible output. Physical recovery
and discard are recorded by material flow. Ineligible fragments may remain in the
reaction mixture. Tn5 insertion mechanism, product frequency, and amplification
with other primers are outside this check.

**Why.** The ten local-ownership pilots contain 78 steps across 17 `StepKind`s but
mostly lack exact molecular inputs and outputs for a reaction-level proof. Five
boundary protocols add gap-sealing capture (smMIP), circle copying (FISSEQ), RNA
ligation/dephosphorylation (Small-seq), a symbolic fold (MALBAC), and a restriction
fill/contact join (in situ Hi-C). An independent audit of all 15 currently yields
25 established, 29 conditional, 114 unresolved, and zero contradictory *local claims*.
The two FISSEQ sequence transitions and the in situ Hi-C fill/junction can be checked
without inventing bases; the other examples expose missing state or source evidence.

**Review when.** Add a primitive only after a real protocol provides explicit inputs
and outputs whose relation it can check. Make a contradiction test for each new rule.
Broaden molecular-state coverage before considering this audit for publication gating.
Keep the four statuses per claim; do not compress them into a single protocol pass.

## 2026-10-15 — Protocol directories assemble their own reaction graphs

**Decision.** Each documented protocol owns the assembly of its typed reaction graph in
its own `tools/` module. The local graph states the ordered operations, inputs, outputs,
selection and discard decisions, evidence boundary, and final sequencing material.
`build_page.py` may remain a small executable entry point; a `PAGE_FILE` module may instead
use the central command. Protocol-specific citations, oligo displays, read layouts and
evidence notices belong with the protocol even when its molecular constructors are
inherited from a published predecessor.

Reuse molecular constructors and bounded chemistry operations when they express the
same operation across protocols: a cDNA amplification front end, an adapter ligation,
or a family member's published molecular state are examples. Such helpers accept the
caller's source-specific states and choices; they do not choose a named protocol's
reaction order or evidence status. A protocol that inherits another published method
may import that method's molecular constructors explicitly. Its own graph still shows
where that branch enters and what happens after it.

A bounded operation may contain several graph steps when the same sequence is supported
for every caller. Its name, inputs, outputs and scope should make those steps clear at
the call site. Reused molecular states belong in a model module with a stable import
path, separate from the page renderer. Source-specific definitions must not be moved
into `lib/` merely to make that import convenient.

**Why.** The ten-protocol ownership pilot found that a local `protocol_graph()` which
only calls a family graph builder hides the reaction sequence outside the protocol
directory. It also lets a change to one family builder silently alter several protocol
schematics. Local assembly makes the source boundary and reaction order reviewable
where the protocol's oligos and final construct are defined.

**Review when.** Revisit this boundary if the same reaction sequence is independently
verified in several protocols and duplication causes demonstrable drift. Share the
smallest invariant operation, retaining each protocol's visible graph assembly and
source decisions. Graph completeness and source-text coverage remain separate checks:
a publishable graph does not prove that every oligo has been transcribed exactly.

## 2026-10-14 — Local source text guards exact graph oligo inputs

**Decision.** `tools/selftest_source_oligos.py` checks exact, non-inferred oligo and
adapter input sequences already declared in a protocol's `ProtocolGraph` against
locally extracted source text. It runs across the catalogue by default and skips a
protocol when the defining source text is absent. A protocol module can declare
`SOURCE_OLIGO_EXCEPTIONS = {"material_id": "reason"}` for a known case where
verbatim comparison is inappropriate; stale and reasonless entries fail. The
test is separate from the normal offline site build because downloaded source
documents are never committed.
`--details` lists the unrepresented graph input IDs so the aggregate coverage count
remains actionable without treating an unavailable sequence as a transcription error.

**Why.** A model constant and a hard-coded test expectation can share the same
transcription mistake. Matching the model against a separately extracted source
document catches that error. The check requires every fixed base to agree, while
allowing a model N position to match a concrete source base. It covers only whole
input oligos with exact sequence states; unmodelled inputs, placeholders, source
modifications, and reaction order still require source review. A hit in extracted
text is a pointer to evidence, not proof that the intended source or oligo role
was interpreted correctly.

## 2026-10-14 — Every protocol receives an oligo source review

**Decision.** `catalogue/protocol_oligo_audit.tsv` tracks an explicit source-level
review for every entry in `catalogue/ours.tsv`, including pages that make no visible
missing-sequence claim and entries still at notes status. `tools/audit_protocol_oligos.py`
syncs this census and records the sources read, oligo roles checked, open roles, and
conclusion. A `reviewed` row means the named source scope was examined; it does not
assert that every oligo is published or that the molecular model is complete.
`limited` records an audit stopped by unavailable or ambiguous primary evidence.
Unresolved oligos asserted on public pages continue to use the separate, digest-bound
`oligo_source_audit.tsv` below.

**Why.** A page without a visible caveat may still omit an oligo or rely on a shallow
reading of the paper. The source-level census gives those omissions a durable work
queue and preserves the precise boundary between published bases, inference, and
unavailable material. Raw-read consensus can support an explicitly labelled inference
only when the dataset accession, processing, and cross-checks are recorded; it cannot
establish chemical modifications absent from a synthesis source.

## 2026-10-13 — Missing oligo claims have a source-review ledger

**Decision.** A schematic that says a primer, adapter, linker, barcode or sequencing
entry sequence is unavailable creates an auditable source-review obligation. The
checked-in `catalogue/oligo_source_audit.tsv` records one row per affected protocol,
the exact limitation signals currently rendered, the defining and supplementary sources
actually checked, and whether the sequence was recovered, confirmed absent, mixed across
components, or found not to be an oligo gap. `tools/audit_missing_oligos.py` derives the
candidate set from built public pages and fingerprints their current signals; completed
reviews whose rendered evidence changes become stale instead of silently remaining valid.

The ledger is a work queue and evidence boundary, not an authority for bases. Recovered
sequences and modifications still enter protocol notes and molecular constructors only
after verification in the original paper, supplement, detailed protocol or authoritative
vendor document. A secondary schematic can identify what to search for but cannot turn an
unverified sequence green. Sources that remain inaccessible or omit the oligo are named
precisely; “not found” without a list of checked materials is not a completed review.

**Why.** Prose search misses protocols produced by shared factories, while isolated page
repairs give no guarantee that every asserted gap was revisited. Deriving candidates from
the rendered output covers both direct and factory-generated pages. A dated, digest-bound
review preserves the human source-reading step that construction functions cannot infer.

**Review when.** Replace text-signal discovery with typed source-gap objects once all
protocol factories can emit them directly. Keep the ledger and stale-review behavior: a
typed model should make discovery more exact, not erase the record of what was checked.

## 2026-10-12 — Protocol completeness is a typed material-provenance graph

**Decision.** A complete protocol is represented as a directed acyclic hypergraph. Material
nodes include the biological template, molecular intermediates, structural oligos and
adapters, catalysts, selection reagents, sequencing libraries and material-bearing side
products. Typed step nodes consume one or more materials and create one or more new
materials. Construction is topological: a step may consume only existing nodes and may
produce only new nodes, making cycles and duplicate producers unrepresentable.

Every material branch ends explicitly in sequencing, discard, QC, stored intermediate or
an explained unresolved disposition. At least one terminal is a sequencing library. Every
sequencing library must have directed, molecule-contributing provenance from a declared
primary template and an exact sequencing plan or an explicit source limitation. All steps
and materials belong to one weakly connected protocol graph; connection through a reagent
does not substitute for directed template provenance.

The graph is typed rather than merely connected. PCR, ligation, digestion, tagmentation,
reverse transcription, selection, splitting, pooling and other operations impose their own
input and geometry contracts. Catalysts and conditions participate in a step without being
treated as incorporated sequence. Relevant material-bearing side products are accounted
for; the graph does not enumerate salts, hydrolysis products or every failed molecule.
Population operations may group a documented class of non-library products in one waste
node rather than pretending their proportions are known.
An operation name does not establish a non-library class: tagmentation does not
universally require a second, discarded output. Each protocol declares product
classes from its own adapter geometry and sources. A single represented class is
not a claim of complete experimental recovery. Every declared side product still
requires an explicit fate and is rendered automatically; source completeness must
be checked against the originals rather than inferred from an output count.
Likewise, binding a protein or probe to a molecule does not by itself declare a
separation. Binding requires an explicit partner, while retained/rejected fates
are required when the protocol actually declares selection or capture.

Circle closure has structured geometry for the same reason adapter ligation does: a
closed product cannot reveal whether the source used direct single- or double-strand
intramolecular ligation, splint-assisted ssDNA closure, overlap assembly or gap sealing
of a copied probe. Every circularization step records one of those mechanisms or an
explicit source limitation; the word “circularize” is not itself evidence of an end
configuration.

Process validity is distinct from completeness relative to an authority. Each reviewed
paper/manual operation or deliberate scope item is recorded as a source item and mapped to
a graph material/step, or explicitly excluded with a reason. This cannot discover a source
step a curator never recorded, but it makes the reviewed scope auditable and prevents a
connected graph from being mistaken for a complete transcription by itself.

`ProtocolGraph.require_publishable()` is the eventual source of documented/publication
eligibility. Linear `Workflow` objects acquire a graph in lock-step as a migration aid, but
generic construct-changing transitions are not publishable. Rendering is derived from the
native graph once a protocol has migrated; parallel sequencing outputs receive separate
provenance paths. The graph renderer lists every non-sequencing terminal and draws its
molecular state when present. When no state is available, the page says so explicitly.
A produced condition that drives a displayed reaction has a separate provenance
view when its producer is drawable. An assay result can control production
while its analytical aliquot remains outside the production template path.
The view starts at the most recent shared preparation already shown.
The page author need not redeclare those branches as annotations. When the model validates
distinct molecular off-product classes and can construct their states, represent each as
a separate graph material. The sci-ATAC-seq 2018 T5/T5 and T7/T7 products use the same
loaded-end constructors as its retained T5/T7 product.

**Why.** The earlier model strongly checked bases and individual reaction geometry, but a
page could still omit a branch, disconnect an intermediate from its inputs, or declare
itself documented manually. A typed graph combines local chemistry guarantees with global
material accounting and makes completeness an executable property.

**Review when.** Refine terminal categories or population semantics when a real protocol
cannot be represented without false detail. Do not weaken directed provenance or source
coverage merely to make an incomplete legacy page pass.

## 2026-10-10 — Catalogue entries require a protocol name

**Decision.** A method enters the protocol catalogue only when its authors or vendor give
the workflow an explicit name. A paper that happens to describe an interesting sequencing
procedure is not enough: do not invent a catalogue name from its assay, paper title or a
descriptive phrase. Acronyms, versioned product names and explicitly titled modifications
of an established method all qualify. Closely related named protocols remain separate.

**Why.** A stable, source-owned name makes the catalogue unit reviewable and searchable,
and prevents arbitrary boundaries around every one-off library preparation found in a
methods section.

**Review when.** If an important unnamed chemistry cannot be represented through a named
parent protocol or a reusable concept page, reconsider whether concept pages need a more
prominent role; do not silently lower the catalogue bar.

## 2026-10-09 — Citation counts are dated discovery metadata

**Decision.** The protocol index may show citation counts for defining papers and filter
on them, but normal builds never query a citation service. A manually invoked script
resolves the DOI set against OpenAlex and replaces a checked-in snapshot containing the
count, OpenAlex work ID and retrieval date. The index labels the values as a dated
snapshot.

A missing paper or unresolved DOI is not zero citations. Such protocols remain visible by
default when a citation threshold is applied, with a separate control to exclude entries
without citation data. Commercial protocols without a defining paper are labelled as
commercial rather than assigned a synthetic count. Citation numbers rank discoverability,
not scientific quality or evidentiary authority.

Every defining DOI has a row in the snapshot, including an explicitly unresolved row.
Adding or removing such a protocol therefore requires running the manual refresh command;
the offline index loader rejects catalogue/snapshot drift without making network access a
normal build dependency.

**Why.** Citation count is useful as the catalogue grows into niche protocols, but it is
mutable external metadata and varies by provider. A deliberate snapshot gives useful
filtering without making builds network-dependent or pretending the number is live.
DOI-exact lookup avoids title matching.

**Review when.** Refresh the snapshot when maintainers want a newer view, or reconsider
the provider if its DOI coverage or count definition stops being useful. Do not schedule
automatic refreshes without revisiting this decision.

## 2026-10-09 — Identifier semantics belong to the molecular model

**Decision.** Barcode and UMI meaning is stored as format-neutral structured metadata on
the `Segment` that carries the bases. A molecular feature has a stable logical identity,
a controlled role, an encoding/source class, and optional multipart group, part and
whitelist reference. These semantics are independent of the displayed bases, placeholder
letters, colour tag and any external interchange format.

Construction and strand-transform helpers preserve feature identity. A final library's
identifier cycle ranges are derived from its annotated segments, sequencing-primer landing
sites, primer direction and declared run lengths. Pages render those computed locations;
they do not maintain a second hand-written read layout. Whitelist references identify an
authoritative list but do not require committing third-party sequence lists to this repo.

The repository does not infer semantics from names such as “barcode”, from `N`/`X`, or
from the legacy `cbc`/`umi` presentation colours. Those signals are ambiguous: the same
colours are also used for non-identifier chemistry. Unknown encoding is stated as such.

**Why.** Identifier positions are useful beyond any one exchange format: they support
read-cycle explanation, processing configuration, protocol comparison and validation.
Keeping them in the construct makes every renderer consume the same molecular truth and
prevents prose tables from drifting when a construct changes.

Read-content tables follow the same rule: derive R1, I1, I2 and R2 content from the final
construct, primer direction, feature annotations and declared run lengths. Index reads are
auxiliary demultiplexing reads; identifier-only reads are extracted rather than aligned;
payload reads enter sequence analysis; undeclared roles are shown as not acquired. A small
structured override may be added for exceptional processing, but cycle layouts must not be
duplicated as page prose. The opt-in pilot spans SMART-seq2, Drop-seq, 10x 3′ v3,
ATAC-seq, SMART-seq3, TIME-seq, 5′ direct-capture Perturb-seq, 10x single-cell ATAC,
sci-RNA-seq3, inDrop v1, scNOMe-seq and CITE-seq. Together these exercise ordinary
payload, identifier-only, mixed identifier/payload, index-carried cell identity,
multimodal final libraries, custom short and absent reads before catalogue-wide use.
Processing overrides use a controlled vocabulary and may state handling when clipping,
unresolved proprietary sequence or protocol-specific analysis makes it impossible to
infer safely from molecular features alone; they never duplicate cycle layouts.

Standard sequencing-primer identity is likewise derived from the completed construct.
Protocol modules declare which read roles were acquired; the shared model matches canonical
TruSeq/Nextera primers to the final sequence and derives strand and direction. A protocol may
declare a primer locally only when the source specifies a genuinely custom primer. Missing or
ambiguous standard matches fail during construction rather than inviting a local relabelling.
Existing protocol modules should migrate to this rule as their chemistry is reviewed.

A subsequent 50-protocol expansion made three further distinctions explicit. A primer
site present on a construct is not proof that the corresponding read was acquired, so
protocol models declare acquired roles separately when the run omits an otherwise valid
primer. A schematic placeholder with a source-known molecular length records
`length_bp`, preventing its drawing width from becoming a false cycle span. Finally,
technical-only index reads are not called demultiplexing reads unless a structured sample
index feature is actually present. These rules are enforced in the shared renderer and
consumed by protocol modules; pages do not restate their cycle maps in prose.

An insert or cDNA placeholder with no molecular length never expands to fill a declared
run length. Its row starts at the computed cycle, calls the extent molecule-dependent, and
warns that a short molecule can read through into the opposite library end. This is the
same geometry in Atrandi, 10x, Parse and other variable-insert libraries; protocol pages do
not independently guess how many cycles contain payload.

The read-content section is now a publication invariant rather than an opt-in feature.
The preferred tier is computed from exact primer geometry; the second tier is a structured
source-declared layout for proprietary or otherwise unavailable primer sequences. At the
site-build boundary, a legacy page that supplies neither receives one explicit unresolved
``Sequencing output`` row. That last tier is deliberately uninformative: it prevents silent
omission while never guessing read names, direction, cycle boundaries or analysis handling.
Source-dependent stand-in pages receive the same row. As legacy models gain authoritative
data, their structured declaration replaces the fallback automatically.

**Review when.** Add an exporter only if a useful target format is chosen. It must consume
this model rather than becoming another source of protocol data.

## 2026-10-09 — CRISPR-MIP analysis is a downstream repository

**Decision.** This repository retains the published CRISPR-MIP protocol, reviewed source
note, chemistry model and schematic. Project-specific work around that protocol — GC-bias
analysis, dataset investigations, proposed experiments and live troubleshooting — belongs
in the sibling `chem_crisprmip` repository.

The dependency runs one way: `chem_crisprmip` may use models and primitives from `chem`,
but protocol pages and site builds in `chem` must not depend on the analysis repository.

**Why.** The chemistry catalogue should remain a reusable explanation of published library
construction. Active analysis has different data, tooling, privacy and revision needs and
should not enlarge or leak into the public protocol site.

**Review when.** Move material back only if it becomes a reusable chemistry primitive or a
necessary part of accurately documenting the published protocol.

## 2026-10-09 — SVG is the default schematic renderer

**Decision.** Protocol diagrams render as SVG by default. Sequence and annotation content
remains SVG text, not outlined paths, so readers can select and copy it. Each SVG keeps an
intrinsic width derived from its character grid and sits in a horizontal scroll port;
narrow screens must scroll rather than shrink bases below the established font size.

Reaction and construct diagrams use SVG. Ordering-oligo lists remain raw HTML text with
explicit 5′ and 3′ ends, because direct selection and copying into an order form matters
more there than geometric presentation.

A reaction diagram is not a character-grid construct placed inside an SVG element.
Reaction pages build a `Workflow`: one initial molecular state followed by ordered
transitions. Each transition consumes the workflow's current state, so its input cannot
drift from the preceding output. The shared renderer draws every state once and connects
them with labelled vector arrows. Plain construct panels remain appropriate for final
libraries, primer binding and other states that are not transformations.

The molecular drawing grammar is also semantic. `Scene` emits typed strand, binding-span
and process-arrow geometry; the SVG renderer turns those into directional strand boxes,
brackets and vector arrows. It never recognizes `^^^^` or `<--------` after the fact.
Concrete named `Segment` regions carry hover text generated by the model, including a
known length and a calculated Tm for sufficiently long unambiguous DNA. Symbolic or
ellipsis-length regions do not claim a length. Explanatory labels use the
proportional interface font; bases remain monospaced and selectable.

Linear placement is not used for an assembly whose meaning depends on a loop, fold or
branched hybrid. Such assemblies use a topology constructor: callers declare the intended
complementary spans and molecular connections, the constructor rejects incompatible
bases or impossible end order, and the renderer lays out that validated graph. The layout
is schematic rather than a thermodynamic structure prediction. This rule is independent
of polymer type and therefore applies to DNA, RNA and mixed hybrids; a future external
folding engine may supply coordinates, but not replace the declared-pairing constraints
that establish what the protocol intends.

The nucleotide-resolved fold is a planar graph: a candidate with crossing backbone,
pairing or junction edges is invalid. Layout hints describe biology that pairing alone
cannot choose (for example, keep a target RNA straight), while unpaired runs between
bound spans are flexible joints by default. Among satisfying layouts, the renderer favours
short routes, fewer bends and directions close to straight. Layout and tie-breaking are
deterministic; any future stochastic optimiser must take a fixed, checked-in seed.

Sticky-end adapter ligation is drawn as two states: the ligation-ready dA-tailed molecule,
then the sealed product. In the product only, subtle semantic background spans distinguish
the insert from ligated components. Background identity follows the reagent identity, so
two copies of the same adapter at opposite ends share a colour; it is not assigned by
left/right position or inferred from sequence punctuation.

A reaction panel stays aligned to the normal text column when its intrinsic content fits.
Only an oversized panel may expand toward the viewport edge; it scrolls horizontally once
the viewport itself is narrower than the construct.

The original character-grid HTML renderer remains available through
`panel(..., renderer="legacy")` for comparison and possible future uses, but is not
duplicated invisibly in SVG pages.

**Why.** SVG permits clearer molecular geometry without forcing long libraries into
unreadably small responsive images. Raw oligo text preserves the simplest ordering
workflow, while conditional breakout gives complex reactions room without misaligning
every short diagram from the prose.

**Review when.** Revisit the visual grammar as richer topology is added. Keep reaction SVG
text selectable, retain fixed-scale horizontal scrolling and the legacy fallback, and keep
ordering oligos as copyable text.

## 2026-10-07 — One schematic per protocol

**Decision.** A public schematic represents one protocol, using that protocol's defining
paper as its primary authority. Do not publish aggregate “family” schematics. Related
papers may be linked when they clarify or extend the protocol, but their chemistry must
not silently enter the defining construct.

Commercial protocols without a defining paper are allowed. In that case, the current
authoritative vendor manual is the primary source.

**Why.** A family page obscures which source supports a base, oligo, or reaction and makes
closely related methods look interchangeable when they are not.

**Review when.** Revisit only if the site gains an explicit comparison view. A comparison
view would sit above protocol pages; it would not replace them.

### Preprint names that change at publication

When the same chemistry is renamed between its preprint and journal article, it keeps one
protocol page under the published name. The earlier name is an explicit catalogue alias,
so it remains searchable and its paper remains linked, but it must not create a duplicate
schematic. This applies only when the sources establish identity of the workflow; related
or versioned methods still receive separate pages. Spatial-CUT&Tag, introduced as
hsrChST-seq, is the first recorded instance.

## 2026-10-07 — Schematic pages are diagrams, not research reports

**Decision.** Public protocol pages contain the source link, key oligos, construct-changing
steps, final library structure, and read layout. Literature comparisons, evidence logs,
performance results, unresolved alternatives, implementation trivia, and extended
reasoning belong in research notes. A short caveat remains on the schematic when it is
necessary to prevent an inferred structure from looking published.

The public front page is a compact protocol catalogue. It does not expose evidence logs,
build statistics, research-note summaries, or explanatory project prose. A finished
schematic may offer one quiet **Research notes** link to its main note.

**Why.** The useful unit for a reader is the molecular construct and how it changes. The
research trail remains valuable, but it should be available on demand rather than compete
with the diagram.

**Review when.** Revisit after observing real navigation needs, not to accommodate more
metadata on the front page.

## 2026-10-07 — Enforce invariants in the functions that build the model

**Decision.** Properties the repository intends always to hold must be enforced by the
construction path, rather than restated as protocol tests.

Examples:

- derive complementary strands with `complement_segments` or `revcomp`;
- draw multi-strand states with `Scene`, which rejects non-pairing columns;
- assemble adapters from canonical `illumina` / `nextera` components;
- construct recurring end-prep, hairpin and dumbbell states through `endprep`, `hairpin`
  and `dumbbell`, so overhang compatibility and topology are enforced once;
- construct chromosome ends and phased terminal adapters through `telomere`, so every
  repeat phase is derived from one motif and every telomere drawing retains its native
  duplex-to-3′-overhang geometry;
- locate sequencing primers through `seqprimers` while building the page, so a missing
  site makes the build fail;
- construct uncertain segments through helpers that apply `inferred=True`, rather than
  relying on every caller to remember the evidence styling.

Tests remain appropriate for source transcription, behavior at an API boundary, and
scientific claims that cannot be made true by construction. They should not merely repeat
lengths, temperatures, step counts, or prose already stored in the model and notes.
Shared primitive behavior is checked once in the repository-level suite; protocol suites
do not rerun the same shared checks.

An exact oligo list beside a schematic does not make a prose reaction state molecularly
complete. When an authoritative source gives the relevant oligo, a construct-changing
step must consume named `Segment`/`Scene` structures derived from it and show the annealed
region, exposed end and resulting junction. Plain `Row` prose is reserved for sample-level
operations that do not change a construct, or for a structured source-limitation state.
Hybridization-guided barcode adapters use `HybridizationLigationRound`, which reconstructs
the splint from the incoming and barcode arms and rejects incompatible sequence geometry.

**Why.** An invariant checked only by a test can still be bypassed by another caller. An
invariant encoded in the API keeps the logic at the point where the state is created and
makes every consumer safer by default.

**Review when.** When a test looks like a restatement of model content, first ask whether
the model API can make the invalid state unrepresentable.

## 2026-10-08 — Reaction junctions and sequencing-primer sites are part of the drawing

**Decision.** Every covalent ligation shown in a construct is marked at the exact boundary
with `** ligation`. Callers name the two adjacent segments through `Scene.junction` or
`junction_row`; the renderer refuses a missing or non-adjacent boundary.

Every finished library also shows its declared sequencing primers annealed to the final
duplex, including extension direction. `seqprimers.diagram` derives those positions from
the same `seqprimers.locate` result that validates the library. A protocol for which a
primer sequence or site is genuinely unavailable must say so explicitly instead of
silently omitting the binding diagram.

Human-readable bracketed role tokens are orientation-independent display text. Reversing
a strand may reverse molecular sequence, but must never render prose backwards.

**Why.** Junctions and primer sites are chemically important relationships, not captions.
Anchoring them to named model segments keeps them visible and makes diagram drift a build
error.

**Review when.** Revisit the marker glyph or layout if readability demands it; retain the
named-boundary and computed-primer requirements.

### Adapter-end geometry

Every adapter-ligation step also shows the ligation-ready adapter end before sealing.  If
the authoritative source gives the overhang, the drawing includes its polarity, bases and
the substrate end it pairs with; blunt ends are stated and drawn as blunt.  Splinted
ligations show both ligating oligos annealed side-by-side on the splint, including the
unpaired adapter tails.  The sealed product remains a separate state with the covalent
junction marked at the exact segment boundary.

If the source identifies an adapter-ligation reaction but does not disclose the end
geometry, the page says that the adapter overhang is not reported.  It must not replace
the missing bases with a generic sticky end or infer them merely from the final library.
This availability is structured construction data, not an optional prose caveat, so the
shared page path can require and render one of the two states: known geometry or an
explicit source limitation.

**Why.** A ligation product alone hides the chemical compatibility that made ligation
possible.  Showing the reagent end distinguishes blunt, cohesive and splinted reactions;
an explicit unavailable state prevents a sparse drawing from looking like evidence that
the end was blunt.

### PCR primer-binding geometry

PCR transitions use structured geometry and show the template before amplification.
Exact geometry uses primer and template sequences to show both binding sites, extension
directions and amplicon boundaries. Regional geometry can show a source-named target
region for a primer pool with unspecified coordinates.

Single-contact geometry checks one primer on a specified strand of a source-qualified
duplex. The reaction view marks the opposing site unresolved and omits the amplicon
boundary. The verifier reports the local pairing and full PCR geometry as separate
claims. A footprint on a representative sequence belongs in a conditional reference
view when the actual precursor is unresolved. Use unavailable geometry when the
evidence supports no usable contact.
Strand-contact geometry checks local initiating contacts against named strands
in the actual incoming scene. The primer for each contact must be a structural
input to the PCR. This supports single-stranded and asymmetric founders
without requiring a completed duplex or assigning a full amplicon. A closed
circle can carry a footprint across its closure. The check pairs only the
supported site and makes no strand traversal claim. A reaction with several
template inputs names the material carrying the checked contacts.
Every PCR needs assigned primer sequences or a source-scoped exception for
that step. Use source-backed inferred primer families where the evidence
supports them, with variable index windows and provenance marked. Keep
assignment separate from placement. Known primers can enter an incompletely
resolved template. A geometry limitation alone does not excuse a missing
primer. The catalogue PCR audit reports these as errors while the existing
site builds continue during follow-up.
Published deoxyuridines in a DNA primer are declared at their actual
positions. The contact preserves the physical U bases and any verified
terminal group. A local pairing check leaves polymerase behavior and
complete product geometry open.

**Why.** PCR defines which part of a molecule survives and which adapter tails are added.
A finished amplicon by itself cannot distinguish those choices or reveal an incorrectly
oriented primer.

## 2026-10-07 — Evidence and uncertainty remain visible but secondary

**Decision.** Research notes retain the detailed evidence vocabulary (verbatim, derived,
and unpublished). On a schematic, an inferred molecular region requires all of:

1. a concise page-level caveat;
2. an `INFERRED — …` caption on the affected step;
3. inferred styling on the affected bases.

Do not add uncertainty prose to unrelated steps. Exact bases unavailable from an
authoritative source may be represented as length-preserving placeholders instead of
copying a secondary sequence into the main construct.

**Why.** Hiding the research trail must not turn a model into an unsupported assertion.
The three signals make the boundary clear without turning the schematic back into a
research report.

## 2026-10-21 — Compare declared sequence parts locally in the browser

**Decision.** The annotation tab compares exact nucleotide strings from independently
owned protocol declarations. Deduplication joins sequence identities while preserving
protocol occurrences, roles, locators and inference/reference status. Canonical parts
may be recognized inside declared concrete oligos; the match establishes identity only.
Unknown regions remain boundaries. Inferred associations require explicit opt-in.
Protocol suggestions are capped navigation aids, with common and overlapping support
prevented from inflating the apparent evidence. The submitted sequence stays local.

Sample-sheet export locates variable-width index gaps directly between known Illumina
flow-cell and sequencing-primer binding sequences. Protocol matches and structured
sample-index features do not gate extraction or override the kit binding geometry. Instrument and preparation/demultiplexing workflow
jointly select the manufacturer-documented transformation and output column. Unresolved
index values or unsupported combinations remain unexportable. A matching sequence does
not verify source transcription, chemistry, experimental index pairing or run settings.
See [implementation and profile scope](plans/sequence_annotation.md).

**Why.** Shared adapter sequence is useful for discovery but does not identify a
protocol. Instrument name alone is insufficient to determine sample-sheet i5 orientation.

## 2026-10-21 — Separate primer-pair export from sequence discovery

**Decision.** Keep the sequence annotator and sample-sheet index tool in separate tabs.
Sample-sheet rows accept two unlabeled primer sequences in either order, with either
omitted. Kit binding geometry determines i5/i7; users do not choose candidate roles.
Agreeing placements are deduplicated without identifying experimental chemistry.
Conflicting values or unresolved supplied primers block their row. The requested defaults
are NovaSeq X and manual bcl2fastq; users can change instrument and workflow independently.
Missing input stays an empty column, and an i5-only row is explicitly partial.

Per-region annotation selectors display concrete matched primers/components in query
coordinates with flanks, including contained overlaps and reverse complements. This is
an exact sequence comparison, not a molecular binding diagram or an annealing claim.

**Why.** Batch index extraction needs paired inputs and reusable primers, while sequence
discovery benefits from inspecting alternative exact matches within a highlighted region.

## 2026-10-21 — Reuse Python in the browser for annealing

**Decision.** The user approved a browser-only exception for pinned Pyodide 314.0.7.
The Anneal primers tab loads it on demand in a module Web Worker from its versioned
jsDelivr distribution. The Python/site build stays offline and standard-library-only;
no runtime binaries, additional Python packages, npm dependencies or Rust build are added.
The normal build bundles our existing Python modules as generated site-local JSON.

Candidate discovery lives once in `lib/annealing.py`; the existing Scene and topology
constructors validate selected arrangements and generate portable SVG. Both supplied
sequences stay in their physical 5′→3′ identity. Alternative exact spans, repeated sites,
padlock target assignments and competing maximal arm boundaries remain selectable.
Unknown N bases can remain unpaired, including in padlock backbones, but never count as
known base pairs. Search/size/time limits are visible and cancellation stops the worker.

This tab reports possible pairing geometry. It does not predict the preferred fold,
binding probability, polymerase activity or successful ligation. Source-qualified protocol
claims are not inferred from user-entered sequences. Coordinate responses retain the
original strand spans, overhangs, arms, backbone and target gap. The runtime loading,
network failure/retry, worker responsiveness and SVG export have real-browser coverage;
the shared molecular behavior and build packaging have offline checks.

**Why.** Reusing Python avoids independently maintained Python/browser chemistry code.
The accepted tradeoff is an initial runtime download/startup; subsequent operations reuse
the worker. Prototype measurements and scope are in [plans/annealing.md](plans/annealing.md).

## 2026-10-23 — Distinguish illustrative constructs from experimental instances

**Decision.** `catalogue/ours.tsv` records `representation` independently of completion
status, assay type and public/private section. `illustrative_example` identifies an
invented demonstration; `published_instance` requires affirmative source support,
`own_design` identifies our designs, and `unspecified` preserves unreviewed legacy scope.
The defining paper describes the method, not evidence that invented sequences were used.
Construct status and the DNA-construct-assembly facet identify cloning endpoints; they
must not acquire NGS readiness or index metadata merely to fit a sequencing profile.

Illustrative examples label their invented DNA on the public catalogue and page, identify
source-backed mechanism separately, and retain an explicit scope and unresolved physical
boundaries. They are excluded from sequence-identification and sample-sheet reference
exports. Exact arithmetic/pairing on an example validates only that declared example;
it does not establish published use, biological function, reaction success or yield.

## 2026-10-23 — Keep intended-reference checks separate from unmodelled host chemistry

**Decision.** An explicit overlap-reference geometry can check intended circular base
order alongside an unmodelled host step. It supplies no biochemical pathway, covalent
intermediate, repair mechanism or recovery claim. Its product defaults to inferred
segments, the comparison stays conditional, and the whole transformation remains
unresolved. Magic steps still cannot declare checked reaction relations.

Reference PCR checks name their amplicon when a reaction also outputs template carryover;
known background classes must not be mistaken for additional amplification products.
Linear linker-assembly checks retain external ends and incorporated linker DNA separately
from circular overlap deduplication or nonincorporated LCR splints. These checks compare
explicit declarations; they do not establish enzyme specificity or experimental yield.

## 2026-10-24 — Preserve unresolved historical readout facets

A source-established sequencing endpoint may retain an unresolved preparation
boundary. Adapter installation, strand handling and read structure may explicitly
say `unassigned in model`. This asserts neither publication absence nor equivalence
to a current kit. The schematic identifies its source-supported kit/readout and
unresolved scope. The separate `not yet curated` sentinel remains notes-only;
an unsupported substrate or method branch is not promoted by these facet values.

An identified archive record can establish fixed deposited read lengths.
Record these per run in the sequencing plan's deposited read layout.
Instrument cycle counts and occupied primer sites require their own evidence.

## 2026-10-26 — Filter declared model completeness separately from source review

The index computes its model-completeness filter from a versioned report emitted by
`protocol_graph_panels()` after graph publication validation. No protocol receives a
hand-assigned completeness rating. A missing schematic is separate from a schematic
with no readable current report; the latter remains unassessed.

An assessed graph first distinguishes unmodelled steps or unresolved material fates.
Otherwise, molecular/readout limits record unavailable/regional geometry, a sequencing-plan
limitation, or an oligo, adapter, molecular material or library without a represented
molecular segment. In their absence, inferred objects distinguish an inferred model
from one without declared gaps. Variable
inserts and barcode placeholders alone do not lower the level. Multiple reports combine
conservatively, and malformed or old-version metadata cannot acquire the highest level.

These categories describe recorded model scope. They do not establish complete source
reading, source absence, reaction-check coverage, experimental validity or recovery.
A readout limitation can describe primer-free acquisition without implying a missing
sequencing primer. Chemistry-check claim counts are deliberately not percentages or
completeness grades. The public dropdown states this source/validation boundary briefly;
detailed model signals stay in generated machine-readable metadata.

## 2026-10-26 — Provide an unlisted source-download helper

The site explicitly includes `source-downloads.html`, generated offline from the
outstanding requests in `geturl.txt`. This retrieval helper is excluded from index
navigation, protocol search data and shared navigation, and asks search engines not
to index it. Direct access remains public. It contains source URLs, document/revision
identity and request context, never fetched originals or the local source-root preamble.
A recovered request stays accessible by its original anchor under the closed recovery
list and is excluded from the outstanding count. Removing a request from the ledger
removes its entry from the generated page. The build continues to prohibit publication of raw source materials and internal evidence logs.
The sequencing-boundary review queue supplies an in-page shortlist of outstanding
requests for its flagged diagrams. Each shortcut points to the existing request
anchor with the original retrieval links and document identity.

## 2026-10-27 — Analyze restriction sites from a licensed reference snapshot

The Restriction sites tab searches a pinned Biopython restriction dictionary derived
from REBASE, with its permission notice, copyright and source identity retained in
the shipped metadata. This is a deliberate reference-data snapshot for the requested
tool, like the citation snapshot, not a Python dependency or a redistribution of
downloaded papers. The standard-library refresh tool parses literal assignments;
ordinary builds remain offline and never execute fetched Python.

The browser matcher reuses existing sequence normalization and IUPAC reverse
complement helpers. It reports declared cut-coordinate arithmetic separately from
recognition matches, including reverse orientations, circular-origin matches,
linear-end exclusions, nicking and two-cut geometry. It does not reuse the narrower
source-protocol digest helper or change any protocol's enzyme declarations.
Certain and possible matches remain distinct; additional possible cuts prevent
an unqualified exact-count/unique-cutter result. Resource limits fail explicitly
rather than returning partial counts. Position retention limits affect display
and exports only and are labelled when reached.

CpG, Dam and Dcm sequence-context filters are independent of sensitivity filters.
Context includes motifs overlapping recognition flanks, without changing whole-DNA
cut counts. Exact-name sensitivity facts are curated separately with primary source
links; unreviewed enzymes remain unknown, with no inheritance across product
variants or isoschizomers. Filters do not simulate methylation occupancy, enzyme
activity, digestion yield or reaction conditions. Reference fragment lengths use
top-strand coordinate boundaries; these sequence predictions do not validate a
reaction or a protocol. Custom enzymes are explicitly user-supplied declarations.

## 2026-10-28 — Inspect restriction matches on paired DNA

The restriction tool presents the full query as continuous, wrapped rows in a native
scroll area, before its collapsed enzyme table. It has no overview or separate
window/pan controls. Long sequences virtualize rows while preserving the full scroll
extent and absolute base coordinates. Shared recognition/cut geometries combine
into compact enzyme labels; overlapping motifs remain discoverable on base hover.
Hover or keyboard focus highlights recognition and reveals the associated cuts;
click pins them. Cut paths join vertical strand marks with a horizontal middle
segment. Unwrapped cut coordinates preserve the direction of paths across the
circular origin, with both ends marked in the linear display.

The build derives aligned strand columns and polarity from `Scene.duplex`; the
browser fills those columns with the query and its plain IUPAC complement using
the existing shared sequence helper. This represents supplied sequence and declared
recognition/cut coordinates, not a reaction intermediate or an experimentally
established digest. It needs no Python runtime in the browser. Retained-position
limits remain explicit, while counts and TSV exports use the full filtered analysis.
The SVG export contains the visible sequence rows and any active cut geometry.

## 2026-10-28 — Calculate primer Tm from explicit ionic conditions

The Primer Tm tab starts with the disclosed 1× magnesium and per-nucleotide dNTP
concentrations of KAPA HiFi HotStart ReadyMix PCR Kit (KR0370 v16.25, May 2025).
It does not inherit the generic third-party KAPA preset investigated in
`plans/tm_calibration_sources.json`. Monovalent concentration remains a visible,
editable assumption; the initial 50 mM value is not presented as Roche's recipe.
Editing magnesium or dNTP concentrations labels the calculation custom.

`assets/primer_tm.js` is an independent, reusable implementation of SantaLucia
1998 DNA/DNA thermodynamics and the Owczarzy 2008 salt decision tree, with a 1:1
Mg–dNTP binding equilibrium. The build exports the existing canonical nearest-
neighbour data from `chemdraw`, rather than copying a vendor calculator or adding
a package. The reusable API requires explicit primer, target, monovalent, magnesium
and total-dNTP concentrations. The UI explicitly assumes primer excess over trace
template and converts each-nucleotide dNTP concentration to total by multiplying
by four. Self-complementarity and its concentration/symmetry terms are computed.

The user can exclude a specified 5′ tail; only the remaining binding sequence
enters thermodynamics. Results are estimates under entered conditions, with scope
warnings, not KAPA-validated predictions, folding calculations or reaction claims.
Roche's experimental annealing guidance remains separate: no invented fixed Tm-to-Ta
offset. TSV exports carry units, conditions and model identity. All computation
runs offline in the browser. Numerical checks include independent published worked
examples and documented reference results, not a fit to a third-party preset.
Existing comparative diagram Tm values retain their existing model and defaults.

## 2026-10-28 — Curated method ancestry and independent sequence similarity

Protocol relationships live in a separate registry,
`catalogue/protocol_lineage.json`, rather than molecular declarations. Multiple
parents are allowed; a link records its component scope, evidence locations,
rationale, limits and whether the relationship is source-documented or inferred.
The directed ancestry graph rejects unknown endpoints, self-links, duplicates and
cycles. Curation is partial: missing links do not establish independent origins.
An ancestry edge never authorizes chemistry reuse or fills missing declarations.

The Relationships tab shows source-documented and inferred links distinctly and
offers a separate optional, undirected sequence-similarity layer. Exact known
primer, adapter and fixed-component sequences are strand-deduplicated before
comparison. Only concrete sequences of at least 16 bases, with at least three
different bases and explicitly non-inferred occurrences, contribute. Weighted
Jaccard uses log inverse protocol frequency to suppress ubiquitous platform
handles; it requires two positively weighted shared components and a score of
at least 0.15, retaining three nearest neighbours per protocol symmetrically.
Coverage differences and nested components can affect this heuristic. Similarity
never becomes ancestry automatically, and unknown sequence coverage is not
reported as dissimilarity.

Only successfully built public finished protocols participate; notes, private
work and illustrative examples remain excluded. The normal offline build exports
the relationship payload, full SVG viewer and collapsed local parent/child views
on protocol pages. Evidence remains visible when a link is selected. Neither the
public payload nor the graph includes third-party source documents.

## 2026-10-30 — Reviewed model limits apply to every finder facet

A source-qualified public workflow may retain `unassigned in model` for any finder
facet, including index introduction and amplification. This value describes the
explicit boundary of the declared model; it does not assert published absence or
inherit a current kit recipe. The page must identify its reviewed preparation and
remaining limits, and still pass the unchanged graph, source-inventory and public
page gates. Unknown partitioning also produces an unassigned derived scale, never
an invented bulk designation.

`not yet curated` remains reserved for notes and rejected for published schematics.
These two states must stay distinct: a reviewed source-limited preparation can be
useful publicly, while an identity-only registration remains unfinished. A generic
profile must not supply unsupported indexing, amplification or identifier choices
merely to make a source-qualified page linkable.

## 2026-12-04 — Count PCR primer contributions by material type

A graph PCR declares two distinct structural oligo inputs, or one when the
geometry identifies a single primer species used for both ends. Molecular
reagents such as dNTPs and adapter stocks cannot satisfy the primer count.
For an actual mixed stock, declare the co-present oligo contributions in
an unchanged component view of that stock. A single-species reaction can
have a verified local contact on an asymmetric input while the second
contact depends on a later copy. Declare the primer once and keep the
full PCR geometry unresolved. The input count alone establishes neither
sequence, occupancy nor the resulting product.

## 2026-12-07 — Check the selected cohesive ends

A cohesive compatibility check can name the marked adapter and substrate
ends for each intended simultaneous contact. Each record must come from a
scene in that geometry. One incompatible selected pair yields an
incompatible result. A pair with unknown sequence leaves the result
unresolved if every other selected pair is compatible. A positive result
covers the checked pairing and strand polarity.

An outgoing end in a reagent drawing can be annotated for the next reaction.
It participates in the current check only if selected for that contact.
Keep mutually exclusive or reference-only material classes in separately
scoped geometry views. The legacy scan of available ends remains available
during migration.

## 2026-12-07 — Fill supported gaps with explicitly inferred models

Use reviewed evidence to reconstruct missing parts of the selected
preparation. Where raw data could distinguish the possible sequences or
junctions, review the cited library and sequencing methods first, then
check a matched public deposit and record a bounded attempt. Record what
was observed in the reads and which physical assignment follows from it.
If the reads are unavailable or cannot distinguish the alternatives, give
the concrete limit and use other sources where they support an inference.

The notes identify the evidence, reasoning, and remaining uncertainty.
Mark the affected step and bases according to the schematic evidence
rules. Show the common supported region when several interpretations fit,
or identify a specific alternative as a conditional reference. Inferred
steps can satisfy publication when the source-supported route is usable
and meets the ordinary graph, source-inventory and visible-sequence gates.
An unresolved exact lot, study index, or full oligo order can remain a
stated limit when the schematic makes claims only about established or
supported intervals.

## 2026-12-07 — Keep unrelated molecules separate in reaction views

The main view of a reaction state follows one strand, duplex, or physically
associated complex. Reagents, controls and co-retained molecules can coexist
in the graph. Display independent molecules as separate, labelled groups.
Shared alignment represents a declared molecular relationship. Use a checked
local contact and explicitly unpaired intervals when the evidence supports
only part of the alignment.

Scene rendering separates disconnected groups, including co-present duplexes.
The pairing linter checks declared Scene contacts within each standalone SVG
and within each reaction state of a workflow SVG. The declared nucleotide
columns include one-base contacts and exclude end-modification labels.
Untyped legacy panels use adjacent antiparallel rows.

## 2026-12-07 — Make library preparation and sequencing the default view

Place the sequencing readout after the workflows that produce its libraries.
The intro can link directly to it. Show what each read measures, which identifiers it carries and how
it runs through the final construct where known. Label inferred geometry
and keep consequential source limits visible at the relevant statement or
diagram. The default molecular walkthrough follows the production material
through the reactions that explain this construct and readout. Show changes
to sequence, ends, topology and meaningful selection. Start at a named
intermediate when preceding operations only explain its bench preparation.

Place written procedures, reaction settings, repeated unchanged states,
other material outcomes, detached molecular reference panels and detailed
provenance in closed disclosures or research notes. Give independent
molecular workflows separate labels and disclosures. Each open reaction
should explain a change on the retained route, a contact needed for that
change, or a selection that determines the sequenced material. Use captions
that describe the change to the material and keep operator instructions
with the written procedure. Preserve
the full graph and use its states for the shorter view. Keep consequential
source discrepancies next to the readout or diagram they affect. The
existing source, graph and sequence publication gates still apply.

Keep the experimental read assignments visible at the readout, including
what a mate or index measures when known. Primer tables and compatibility
calculations may be folded. Keep the explanation of each mate and index
beside the final library. Distinguish an identifier in the physical
library from a reported index read. Where a reference provides the
final-library drawing, label the reference at the drawing and state the
experimental readout separately nearby. Scope archive observations to the deposited
sample and place them beside the corresponding readout. For independent
diagrams, name each disclosure for the molecular question it answers.
Group related reference diagrams in one closed section, with separately
labelled views inside, to keep the controls out of the main route.
Place supporting disclosures after the relevant route where possible.
If the visible sequencing diagram and read summary explain the read
assignments, place optional run settings and primer-site tables after the
open molecular route as well. This keeps the readout adjacent to the
molecular explanation that supports it.

Show conditions immediately on hover or keyboard focus of their reaction labels
and gather them in one closed section after the graphical workflow. Keep different conditions for
the same action and collapse duplicate action-and-condition entries.
The open route follows the molecule. Keep bench instructions in a supporting
disclosure or the research notes. Leave a condition beside the affected
diagram when the reader needs it to interpret the molecular change or a
source discrepancy.

Keep the final-library diagram, assignments, primer placement and structured
sequencing run together at the output. The shared builders place that section
after preparation. The site build also moves legacy output views as complete
sections and checks they follow the last reaction. Finished sequencing pages
and direct sequencing previews require graph-derived or source-declared read
content. A missing declaration or generic unresolved notice fails the check.
Record unresolved acquisition or primer geometry against the affected read or
library branch.

Each retained preparation has a single connected graphical workflow.
Follow one representative molecule from a named input to the retained
product and keep all molecular changes that connect those states. Graph
material identity determines whether consecutive views share one lineage.
Identical strand drawings can describe different materials or conceal a
change. Preserve unchanged workups in the full preparation and place
independent controls and extra representatives in closed support. A
genuinely distinct library has its own labelled route.

Conceptual explanations go before the route or in supporting material.
Each needed molecular handoff remains in the graph and in the connected
graphical route. Movie scenes use declared steps and material states.
Narration and shot cuts do not supply reactions or material handoffs.

The presentation audit's flow report screens assembled pages for multiple
open workflows, prose between them and settings in the graphical labels.
Review each hit against the graph and the default page. Distinct libraries
and conditions necessary to explain a molecular selection can be legitimate.
The site build rejects a split detected on a graph-derived route by
comparing the panel endpoints with their declared template lineages.
A workflow assembled without graph identities still needs a presentation
review.

Use one primary diagram per distinct library readout. When the evidence
supports read directions on the final construct, draw them together.
Place calculated landings and primer orders in a disclosure without
repeating the construct. Review visible labels throughout the page so
each identifies a distinct feature, state or transition. If multiple
examples share the same chemistry and read interpretation, show one
representative and keep source variants in the notes. Show a separate
example when its structure changes a contact, identifier position or read.

Use the reagent's function in the selected workflow as its visible name.
A borrowed kit primer can add an index to a library of a different type.
Explain that function where the primer enters and put the product name,
order and source in the supporting detail. Distinguish the oligo that
builds the site from the sequencing primer that later occupies it. Draw
supported intervals and termini even when the complete stock or
junction is unresolved. Place the uncertainty beside the affected
feature and identify the source of any inference.

The retained route accounts for each known strand and interval. If a
strand leaves the route, the graph records the physical selection,
conversion or discard that explains its fate. A local view can omit
flanking regions or companion material when its caption states what
is represented and the full graph preserves their fate. Validate
standalone duplexes and reaction states. When an IUPAC class establishes
a stopping boundary or contact, compute the complementary class and
verify that it supports the stated reaction.

Restart presentation review from the assembled public pages with every
disclosure closed. Check the readout and follow the visible route from
its named starting material to the retained endpoint. Include any
sections injected during site assembly. Record the readout location,
the route and its consequential limits. Before signing off, explain
what each read measures and identify the visible changes that produce it.
Then open each supporting disclosure to check that its label locates the
procedure, alternate outcome or reference view it contains.
The advisory presentation audit ranks candidates for this review.
