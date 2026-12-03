# Molecular transition fallback audit

Status: 20 distinct protocols have a recorded pass, with one sci-CAR-seq
recheck. The first 40 entries preserve the original priority ranking.

The geometry fallbacks and unresolved reaction steps are emergency remedies for a specific evidence or model boundary. Start with steps that install a junction, strand, handle, or identifier. Prioritize a specific product drawn without its precursor and a local transition for which the current code cites usable sequence or end evidence. Retain a smaller set of source-limited controls to test the distinction.

## Rolling catalogue audit

Each loop starts with central refinement, followed by a bounded batch,
integration and verification. Use parallel workers for independent
protocols. Keep cross-protocol model or renderer changes with the central
reviewer. A gap that recurs can earn shared work once the existing local
model and rendering paths have been checked.

Start with clear candidates in the first 40 and move through other uses
of unavailable geometry, MAGIC and unresolved molecular handoffs. Then
review the rest of `catalogue/ours.tsv`, using the presentation audit and
input/source inventories to help order entries. Compare slugs in the
round ledgers with the catalogue between rounds. Include protocols without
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
| 10 | [SEC-seq](../sec-seq__10.1038+s41467-023-39367-8/tools/sec_seq.py#L232) | Adapter ligation unavailable | Compare the cited CG000317 p. 72 reagent and sealed junction with the actual ligation-ready strands. |

### Batch 2 — Compound reactions and first-cycle copying

| Rank | Protocol and model locator | Fallback | Audit target |
| ---: | --- | --- | --- |
| 11 | [GAGE-seq](../gage-seq__10.1101+2023.07.20.549578/tools/gage_seq.py#L200) | Adapter ligation unavailable | Check the printed F-TNA/TA and reverse components and blocker geometry. Track the gap-filled product before index PCR where supported. |
| 12 | [EpiDamID](../epidamid__10.1016+j.molcel.2022.03.009/tools/epidamid.py#L212) | PCR unavailable | Trace the primer-derived final DamID reference back to an explicit pre-PCR state. |
| 13 | [Molecular Pixelation (MPX)](../molecular-pixelation-mpx__10.1038+s41592-024-02268-9/tools/chem.py#L111) | MAGIC | Trace gap fill and ligation of antibody-associated reporters in the same reaction. Review the pixel-template closure independently. |
| 14 | [MOLseq](../molseq__10.1038+s41598-026-41186-y/tools/chem.py#L125) | MAGIC | Extend the local splint work into one complete ligation–photocleavage cycle, then check what enters the next cycle. |
| 15 | [scSPRITE](../scsprite__10.1101+2020.08.11.242081/tools/scsprite.py#L107) | Adapter ligation unavailable, narrowed | Checked five joins. The Y-even physical ligating strand and final PCR sites remain open. |
| 16 | [CROPseq-multi](../cropseq-multi__10.1101+2024.03.17.585235/tools/chem.py#L286) | MAGIC | Separate padlock hybridization, gap filling, sealing, and RCA into molecular states where the selected source supports them. |
| 17 | [MC-4C](../mc-4c__10.1038+s41588-018-0161-5/tools/chem.py#L55) | MAGIC | Trace the first ligation and later circle closure. Audit the separate overlap-PCR boundary used to prepare the T7 template. |
| 18 | [10x Fixed RNA Profiling (Flex)](../10x-fixed-rna-profiling-flex/tools/flex.py#L266) | MAGIC | Check the claimed antibody multiplexing barcode attachment in the GEM and the provenance of the final readout. |
| 19 | [Stereo-seq](../stereo-seq__10.1016+j.cell.2022.04.003/tools/stereo_seq.py#L248) | MAGIC | Inspect the printed splint/MDA primer and separate strand selection, closure, and RCA. Record the exact vendor revision where the article delegates chip preparation. |
| 20 | [nano-COP](../nano-cop__10.1016+j.molcel.2019.11.017/tools/nano_cop.py#L159) | MAGIC | Review the supportive RT and motor-adapter handoffs separately. Determine which incoming RNA/adapter regions are already known. |

### Batch 3 — Regional PCR and precursor states

| Rank | Protocol and model locator | Fallback | Audit target |
| ---: | --- | --- | --- |
| 21 | [sci-CAR-seq](../sci-car-seq__10.1126+science.aau0730/tools/sci_car.py#L241) | PCR unavailable, replaced | Both printed primer arms are checked on representative filled templates after the 72 °C hold. Insert and mixture occupancy remain variable. |
| 22 | [easySHARE-seq](../easyshare-seq__10.7554+eLife.110034/tools/chem.py#L216) | PCR unavailable, replaced | Checked the two cDNA first copies and both primer sites on representative filled RNA and ATAC targets. |
| 23 | [Microbe-seq](../microbe-seq__10.1126+science.abm1483/tools/microbe_seq.py#L134) | PCR unavailable, narrowed | The provisional preprint model shows gap fill and one checked bead landing, with bulk indexing tied to the derived precursor. |
| 24 | [10x Chromium Single Cell Multiome ATAC + Gene Expression](../10x-chromium-single-cell-multiome-atac-gene-expression/tools/multiome.py#L160) | PCR unavailable | Separate the guide-supported gap-fill phase and preamplification. Keep the undisclosed preamp primer sequences as a distinct source limitation. |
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
| 32 | [ChIL-seq](../chil-seq__10.1038+s41596-020-0375-8/tools/chem.py#L271) | PCR unavailable | Check the printed Ad1_noMX and Ad2_index relationships to ss cDNA and mark the unresolved probe/template-switch span. |
| 33 | [Seq-Scope](../seq-scope__10.1016+j.cell.2021.05.010/tools/chem.py#L234) | PCR unavailable | Use the eluted N9-tailed ssDNA to check first-cycle assembly, then carry forward the actual pre-index product. |
| 34 | [DOGMA-seq](../dogma-seq__10.1038+s41587-021-00927-2/tools/dogma_seq.py#L262) | Adapter ligation unavailable | Locate the applicable adaptor oligos and derive the pre-index ligation-ready state independently of the printed finished-library diagram. |
| 35 | [TEA-seq](../tea-seq__10.7554+eLife.63632/tools/tea_seq.py#L239) | Adapter ligation unavailable | Trace the PN-2000094 handoff in the cited revision and check the pre-index substrate. Compare the representational gap with DOGMA-seq. |
| 36 | [Pseudo-seq](../pseudo-seq__10.1038+nature13802/tools/chem.py#L143) | Adapter ligation and circularization unavailable | Reconcile the donor-end discrepancy, then check the source-supported closure landmarks and separate any base-level uncertainty. |
| 37 | [NG Capture-C](../ng-capture-c__10.1038+nmeth.3664/tools/chem.py#L145) | PCR unavailable | Resolve whether the sample index enters on the TruSeq adapter or a PCR primer before assigning a local product. |
| 38 | [MIRACL-seq](../miracl-seq__10.1016+j.cell.2020.08.003/tools/chem.py#L136) | MAGIC | Verify the cited GemCode v2 guide revision and split the supported RT, amplification, fragmentation, and ligation stages. |
| 39 | [POINT](../point__10.1016+j.molcel.2021.02.034/tools/point.py#L128) | MAGIC | Inspect the historical directional library handoff and determine which stages can be reconstructed for the selected POINT preparation. |
| 40 | [DNBSEQ library circularization](../dnbseq-library-circularization/tools/dnbseq.py#L94) | Circularization unavailable | Check whether the known ssDNA and splint-assisted closure roles support a regional end model while leaving selected oligo bases unresolved. |
