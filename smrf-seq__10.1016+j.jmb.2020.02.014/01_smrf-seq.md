# SMRF-seq

Defining DOI: https://doi.org/10.1016/j.jmb.2020.02.014.

## Actually inspected originals

🟢 Associated accepted-manuscript PMC7669280 Methods122–148 and Results52–69; linked published supporting originals gated. Whole-bundle mandatory primer scraper run and relevant source contexts checked; automatically fetched preprints are superseded and not used. Source investigation capped; an inaccessible original remains unresolved, not confirmed absent.

## Molecular scope

Nondenaturing bisulfite selects exposed DNA C-to-U chemical footprints; PCR-derived reference-orientedC-to-T is not physical RNA mutation or loss. Original genomic DNA-extraction and optionalDRIP recipes are source-cited, not imported by family name. Historical PacBio001-143-835-08 and original primerTableS2 remain unreviewed/gated. Direct-lysis conversion is a distinct source branch withD5020, not interchangeable withD5030extracted-DNA branch.

## Readout

Source PacBioRSII6h movies, selected long amplicons and SMRTbell templates; no syntheticUMI, samplebarcode or standard short-read geometry is inferred.

No finished-publication marker: exact source geometry/linked-original boundaries remain uncovered.

## Actual associated-manuscript methods and branches

🟢 Methods130: extracted-DNA route follows source-cited standardDRIP extraction, withProteinaseK2h rather than overnight. Source REs80–120U overnight37°C generate target-flanking fragments no more15kb, then1×AMPure. S9.6immunoprecipitation is optional, not a required component of everySMRF library. Exact extraction/IP recipes remain source-cited boundaries rather than imports from the existingDRIP module.

🟢 Methods138: D5030(ZymoEZDNAMethylation-Lightning) conversion is37°C2h with gentle rotation and **no prior DNA denaturation**, followed by kit desulfonation/recovery. Chemical C-to-U footprints occur in selected exposedDNA; hybridRNA and genomicDNA are distinct physical molecules. PCR-derived reference-orientedC-to-T calls are not a mutation/deletion of RNA. No universal conversion/protection efficiency is predicted. The source linearized, denatured plasmid positive control is spiked into genomic samples; its source-qualified producer and copresence are represented below. RNaseH specificity controls remain distinct experiments.

🟢 Methods140 direct-conversion branch uses approximately30000cells/DPBS, D5020ProcedureB M-Digestion/ProteinaseK25min37°C, then37°C3.5h bisulfite. This differs from extracted-DNA/D5030chemistry. The main Results94 says direct conversion proceeds without S9.6enrichment; the module refuses the invented combination directlysis+S9.6.

🟢 Methods144–148: source locus2–4kb amplicons use PhusionU F555S and study-specificTableS2primers,30–35cycles, with optional1Mbetaine;1×AMPure follows. Nonoverlapping amplicons are pooled in equal amounts (less20products/run),1–2µgpool is concentrated with1×AMPure. Source then names PacBio“2kbTemplatePreparationandSequencing”PN001-143-835-08, explicitly omits prior DNA-damage repair, uses0.8×AMPure for kit washes and25°C1hligation. Full internal ordered operations and adapters remain an opaque historical-kit boundary; these reported modifications are preserved without substituting a modern kit or inventing a damage-repair step. QC sizing/quantification precedes PacBioRSII6hmovies. Source CCS/deduplication/Gargamel footprint calling is computational.

## Source-qualified ancestry and blocked material

MainMethods130 explicitly cites Sanz/Chédin2019 high-resolutionDRIP protocol, reference38 DOI10.1038/s41596-019-0159-1 (refs488–491), for extraction and optionalS9.6IP, with the specific2hProteinaseK modification. This is a component/version-qualified link to DRIP strategy, not whole-library equivalence to either originalDNA DRIP-seq or RNA DRIPc-seq. The2019detailed original itself was not read in this capped pass, so no constructor is imported.

Associated manuscript NIHMS1568681 is explicit; final-VOR method applicability remains unverified. All canonical published SI1–13 requests were gated, including the original locus/primer source targets. Contents and file-to-TableS1/S2 mappings remain uninspected rather than absent. The original exact PacBio protocol and ZymoD5030/D5020documents are directly named targets for later source review. Automatically fetched superseded640094preprint is excluded.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Associated manuscript138 explicitly describes a linearized, denatured plasmid positive control spiked into genomic samples and treated accordingly. The selected non-enriched extracted-DNA graph now starts with a source plasmid-control stock, produces its linearized preparation, then its denatured preparation, and physically combines it with the genomic sample before bisulfite. The plasmid identity, sequence, mass, linearizing enzyme, end geometry and denaturation conditions/mechanism remain unassembled. These honest process boundaries do not establish a full plasmid manufacturing recipe. No temperature or restriction site is invented.

The original control material is copresent, not an independent unpooled control terminal. Downstream population states retain its possible physical material/descendants, with conversion, recovery and copying unquantified. The source's86percent positive-control result is not a universal conversion efficiency. The separate direct-lysis/D5020 paragraph140 is not assigned this spike without evidence; the graph retains that branch boundary.

The original gated_si and pending_vendor items remain uncovered. Locus-specific primers and independent target-amplicon producers, historical PacBio/Zymo/DRIP chemistry, final-VOR applicability, analytical allocations and full run geometry remain substantive limits. No sequencing terminal is added solely to bypass the existing hold, and no missing-information claim or graph-generated source coverage is introduced. The existing private preview is rebuilt and remains explicitly incomplete, without a completion marker.

The source does not locate the genomic plasmid spike relative to optional S9.6 enrichment. This resolved spike route is therefore limited to the non-enriched genomic branch. The enriched branch retains the unassembled control timing/copresence obligation; no post-IP spike schedule is attributed to the manuscript.

## Locus PCR on the recovered conversion product

The associated Methods (PMC7669280, lines 140–144) place locus PCR after
bisulfite treatment, desulfonation, and physical recovery. The PCR view
now uses the incoming recovered population, keeping the exposed
uracil-bearing strand class distinct from other DNA, RNA-associated
material, and the plasmid control where used. Exact locus primer sites
and whole products remain open.

## SMRTbell library quality-control handoff

The associated manuscript's “SMRTbell library construction” paragraph
(PMC7669280, Methods line 148) places library quantification and size
confirmation after kit preparation and before the RS II run. The private
preview follows the produced SMRTbell stock into a separate analytical
sample and a retained production fraction. The source lists gel
electrophoresis or the 2100 Bioanalyzer without assigning the choice or
sample volume for each library.

The same authors' later detailed SMRF-seq protocol, section 3.5 and Note 9,
adapts the same checklist number and describes its own end repair and
ligation procedure. It uses a different pooling and run setup. The original
PacBio checklist, the study-specific library ends, and the run-primer
geometry remain open. [Later detailed protocol](https://escholarship.org/content/qt34k0m8vr/qt34k0m8vr.pdf)


The main Methods name PacBio 001-143-835-08, omit prior damage repair,
and specify 0.8× AMPure for kit washes and one hour of ligation at 25 °C.
Malig and Chedin's later protocol, §3.5 and Note 9, explicitly adapts
that same historical version. It supports the order of end polishing,
blunt hairpin ligation, nuclease treatment and bead recovery as an
inferred reference for the study. The exact vendor original, complete
study adapter and primer identities, and chemistry of the actual
junctions remain open. [Malig and Chedin protocol](https://escholarship.org/content/qt34k0m8vr/qt34k0m8vr.pdf#page=10)


## Extraction before non-denaturing conversion

The defining SMRF-seq Methods delegate DNA extraction to Sanz and Chédin
2019 and shorten proteinase K treatment to two hours. In the cited
procedure, SDS/proteinase K lysis is followed by organic extraction.
The top aqueous phase is retained, precipitated with sodium acetate and
ethanol, washed, dried and resuspended in TE before restriction digestion.
The schematic follows this material handoff for extracted DNA. The study's
restriction conditions and separate direct-lysis branch are independent of
the predecessor extraction.

[Sanz and Chédin, Nature Protocols 2019, steps 3–9](https://doi.org/10.1038/s41596-019-0159-1)


## Version-qualified FUS primer reference

The May 2019 preprint v1 supplementary PDF prints a pair of FUS
primers in Table S2 on p. 12. Figure 1 of both the preprint and the
accepted 2020 article identifies FUS as the native SMRF-seq amplicon
without S9.6 enrichment. The private page transcribes the earlier pair
as a reference for that locus. The published primer workbook and
converted-template contact remain unverified.

[May 2019 preprint v1 supplementary material](https://www.biorxiv.org/content/10.1101/640094v1.supplementary-material)

## Native sequencing endpoint

The defining SMRTbell library construction Methods reports a PacBio
RS II six-hour movie after library quantification and size confirmation.
The graph now terminates the retained material in sequencing and leaves
the QC material on its analytical branch. An Illumina-style read-role
inventory is unspecified. The required primer workbook, historical
PacBio guide and exact native loading geometry remain open.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7669280/)


## Pooled RS II readout

The original GSE130726 sample GSM3772631 identifies a combined NTERA-2 library and reports circular consensus preprocessing before bisulfite alignment. The associated run SRR9080436 uses PacBio RS II. The retained library graph distinguishes the physical polymerase read from its processed consensus. This pooled record leaves individual locus assignments and the occupied historical primer and polymerase contacts open. No reads were sampled. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3772631)

## Same-author SMRTbell comparator

The sequencing readout uses repeated PacBio passes to produce a
consensus for each amplicon, then uses conversion patterns to assign
the original exposed DNA strand. The open diagram follows the
converted genomic preparation toward that endpoint. Extraction, the
preprint FUS oligos and the conditional closed template appear in
separate disclosures. The primary Methods explicitly omit DNA damage
repair before construction of the SMRTbell library. The same-author
methods chapter, §3.5 steps 12–15, provides a conditional sequence for
later workup: ligase inactivation, followed by separate Exonucleases
III and VII acting on unligated or damaged products. The original
PacBio guide and published Table S2 still remain necessary to assign
native stocks and exact locus contacts.
[Defining article, Methods ll. 138–148](https://pmc.ncbi.nlm.nih.gov/articles/PMC7669280/) · [Malig and Chédin, §3.5](https://doi.org/10.1007/978-1-0716-0680-3_15)

## Published FUS primer pair and native reference window

Original published Supplementary Table S2 supplies both FUS primer orders.
Their footprints bound a 2,586-base interval in the selected UCSC hg19
reference. The illustrative exposed window is plus-strand chr16:31,201,413–
31,201,419, with one non-CpG cytosine inside the actual native reference
interval. The drawing shows a conditional C-to-dU conversion and its
reference-oriented T in the copied strand. Figure 1 establishes the
selected non-enriched FUS scope. Exact occupancy of primer sites after
conversion remains open. The archived RS II polymerase read statistics
remain pooled across loci. A computed consensus combines multiple passes.
[Published Table S2](https://ars.els-cdn.com/content/image/1-s2.0-S0022283620301649-mmc13.xlsx) ·
[Exact hg19 window](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr16;start=31200409;end=31202997)
