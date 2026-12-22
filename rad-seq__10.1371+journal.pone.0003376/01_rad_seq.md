# RAD-seq — original restriction-site-associated DNA library

Baird et al.(2008), *Rapid SNP Discovery and Genetic Mapping Using Sequenced RAD Markers*, defining DOI https://doi.org/10.1371/journal.pone.0003376 .

## Sources and scope

🟢 Published PMC2557064 JATS identity, Results72/Fig1, Methods141 and computational-processing145 inspected. Actual main includes the adapter/primer sequences and preparative order. Mandatory bundle scraper returned20hits in the main PDF/JATS twins; pointers and phosphate/placeholder notation verified in the JATS original. RFLP validation primers elsewhere in main are not RAD library oligos.

The standard supplementary ZIP request timed out/stalled and produced no inspected supplemental original. The read main does not identify a named chemistry supplement to substitute for it; an incomplete generic archive is not evidence of absent sequences. Historical Solexa/Phusion product protocols and the directly cited Coyne2004 Y-adapter predecessor remain unreviewed. One chemistry original read in the bounded pass; no independent absence audit or public promotion.

## Source components

🟢 P1's fixed58nt body is identical to the canonical `illumina.NEBNEXT_UNIVERSAL_PRIMER`, imported rather than retyped. Its bottom fixed body is the computed reverse complement. SbfI has top `[body]xxxxTGCA` and bottom `Phos-xxxx[reverse complement of body]`; EcoRI has top `[body]xxxxx` and bottom `Phos-AATTxxxxx[reverse complement of body]`. The source's lowercase x placeholders represent designed sample barcodes:4nt for SbfI and5nt for EcoRI, not molecular UMIs. Particular experimental barcode members remain unassigned. Scene computes their antiparallel placement and preserves source bottom5′phosphate and source3′TGCA/5′AATT cohesive ends.

Whole printed P1 strings are checked against original Methods141 locally, including barcode width and phosphate, and skip when the external original is absent. The generic strict source matcher does not join lowercase x windows, so one precise P1-input exemption covers those two strands; no synthetic source transcript or global parser change. An independent reviewer compared all four whole printed P1 strands, both P2 strands and both PCR primers against the model and confirmed transcription and source phosphate/barcode-width distinctions. This is a critical implementation review, not a full original/linked-material absence audit.

🟢 P2 top is `Phos-CTCAGGCATCACTCGATTCCTCCGAGAACAA`; bottom is `CAAGCAGAAGACGGCATACGACGGAGGAATCGAGTGATGCCTGAGT`. The terminal bottom3′T extends beyond their derived common complementary window. Full ordering strands are shown separately; the computed stem window is a component binding reference, not a complete paired Y fold or sealed genomic junction. Forward PCR primer is `AATGATACGGCGACCACCGA`; reverse is `CAAGCAGAAGACGGCATACGA`. These are respectively20nt/21nt canonical prefixes, not full modern P5/P7 primers.

## Preparation and physical fates

🟢 Selected source SbfI branch: digest37°C15min,65°C20min inactivation, P1 ligation at room temperature20min,65°C20min inactivation, then physical pooling of separately tagged samples. Heat does not remove free adapters or enzymes. Random sonication follows tagging/pooling, producing material with and without P1. This differs from ddRAD's two-restriction-end selection; enzyme/species/phenotype applications remain branches of the original RAD method.

Source shearing averages500bp;300–700bp gel selection/MinElute recovery follows. Quick Blunting Kit end polishing, Quick Spin cleanup, Klenow exo-minus/dATP adenylation37°C, another purification, P2 ligation at room temperature and final purification/50µl elution are separate operations. Unknown reaction durations or historical kit internals are not filled from contemporary recipes. Adapters are ligation-ready source components; complete genomic substrate ends and sealed product junctions remain unassembled.

Five microlitres enter18cycle Phusion PCR; the independent remainder has an explicit unresolved fate. Source intended selection occurs because P1-initiated copying generates the complementary P2 reverse-primer site. Direct binding of the reverse primer to the original same-sense divergent arm is not assumed. This is the source design, not a checked whole-library polymerase relation or guarantee of background depletion. New copies coexist with original templates, non-P1 backgrounds and reaction remnants until actual final300–700bp gel recovery and10nM dilution.

## Readout and limits

🟢 Source reports Illumina Genome Analyzer/Solexa sequencing; exact acquired cycles and primer/end geometry remain unassembled. Methods145 trims reads to barcode plus26nt computationally, which is not an assigned physical run length. The discussion's paired-end future application is not an acquired paired-end run for the selected original preparation.

Source Results72/Fig1 cites Coyne2004 (DOI10.1128/AEM.70.9.5298-5304.2004) for the divergent Y design, not a complete inherited library. Earlier RAD microarray methods establish historical development but are not counted as NGS protocols or imported as equivalent recipes. The private graph retains explicit preparative steps and unresolved molecular geometry; no accepted missing-information or complete chemical-validation claim.

## Bounded public-page review, 2026-10-30

Rechecked one published main original, PMC2557064 Methods141 and Results104. The mandatory scraper reported20hits/2files; actual P1/P2/PCR orderings and barcode/phosphate notation were inspected in the main text. No new chemistry supplement or historical vendor recipe was obtained.

P1 ligation now receives actual rATP and buffer/water supplies. Quick Blunting is an opaque source-named molecular-supply interface rather than an entire kit called a catalyst. The A-tail donor remains the source-written adenine supply with chemical form unreviewed. The P2 functional ligase is constructor-inferred and marked in the preamble and step caption; no particular enzyme or dose is asserted from the historical protocol reference.

The actual5µl amplification-primer mix yields its copresent forward/reverse components. The50µl Phusion master mix similarly supplies polymerase, nucleotide and other components without adding fresh independent doses;40µl water is explicit. Known produced primer bodies now have original-source regression checks because the external-only guard excludes these inventory views. Existing whole P1 fixtures and the precise lowercase-barcode matcher exemption remain unchanged.

Literal inspected source coverage does not cover whole Y/genomic junctions, exact historical products or acquired primer/read geometry. Original `historical_readout` remains required and uncovered. No source-absence claim or public completion marker is introduced.

## P2 before selective amplification

The two printed P2 oligos form a 24-base stem and leave a terminal 3′ T.
The selected sheared distal end has a 3′ dA and pairs with that T. The
representative joined region marks the two covalent bonds and is carried
through P2 cleanup into the PCR aliquot. The full P1 end and PCR founding
copy remain open.

🟡 The selected SbfI end carries a 3′ TGCA on the opposite strand, paired with the printed P1 adapter’s 3′ TGCA at ligation. The preview marks both sealed bonds and retains the unassigned four-base sample barcode. The genomic interior remains a paired placeholder. [NEB Enzyme Finder, SbfI](https://enzymefinder.neb.com/index.html)

## Founding PCR copies and the historical genomic read primer

The complete printed P1 and P2 orders support a conditional two-ended
SbfI fragment. P1-forward anneals to the original strand that carries
P2-B beyond the insert. Its first copy preserves the inline barcode
and creates the complementary P2-reverse site. The second view checks
that reverse-primer contact on the daughter. If first-copy extension
reaches the end, the graph shows the representative amplified duplex
with an unknown genomic interior and barcode member. Coyne et al.'s
modified SAGE Results explain the corresponding selective Y-linker
principle. Their SAGE linkers and PCR recipe were not used for RAD.
[Defining RAD-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC2557064/)
[Original Coyne study, modified SAGE Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC520878/)

The December 2008 Illumina Genome Analyzer oligo document supplies a
genomic sequencing primer reference. Its contact on the selected copy
leads into the inline barcode and then the SbfI remnant. The acquired
cycle length and loaded study run configuration remain unassigned.
The published trimming to barcode plus 26 bases is a computational
boundary. [Illumina customer oligo document, p. 1](https://www.seqanswers.com/filedata/fetch?id=303216#page=1)

## Historical PCR and acquisition evidence

Baird's RAD library Methods report 18 Phusion cycles and delegate the
settings to NEB product guidelines. The PCR now has an explicit programme
input carrying that limit. The historical Finnzymes/NEB F-531/F-532 insert,
sections 2–3, lists HF and GC buffer variants and both two-step and
three-step programmes. The paper gives neither the product variant nor
the selected settings. The November 2007 UMass facility SOP, p. 5, is a
period comparator that identifies an Illumina genomic DNA primer set.
Its facility-specific recipe does not establish the RAD study's setup.

The published Methods identify the data submission as SRA001825.1.
Current ENA and NCBI lookups reviewed in this pass did not resolve that
submission to a verified run manifest. The exact acquisition cycles and
loaded primer are still open. No reads were sampled.
[Defining RAD-seq Methods and Sequence Analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC2557064/) ·
[Finnzymes/NEB F-531/F-532 insert](https://web.as.uky.edu/biology/faculty/mirabito/BIO%20510%202009/pdf%20files/neb%20F-531.pdf) ·
[UMass Solexa genomic DNA SOP](https://cms-tenant2.umassmed.edu/globalassets/deep-sequencing-core/protocols/solexa-genomic-dna-protocol.pdf)

The private preview now draws the primer and its computed landing on
the selected SbfI duplex. This is a compatibility check for the original
Illumina document's genomic primer. That document also gives the same
body for the multiplex Read 1 and paired-end Read 1 primers, so the
contact cannot distinguish the loaded sequencing kit or establish the
study's acquisition cycles. Direct legacy SRA submission and study
lookups did not return a verified run. The later Hohenlohe stickleback
accessions SRX015871–SRX015877 pertain to a separate data set.
[Illumina customer oligo document, pp. 1–3](https://www.seqanswers.com/filedata/fetch?id=303216) ·
[Later data-set attribution](https://pmc.ncbi.nlm.nih.gov/articles/PMC4717917/)

### Official archive lookup for SRA001825.1

The defining Methods cite the submission identifier SRA001825.1.
An NCBI SRA ESearch query returned zero records for each of the
versioned and unversioned identifiers. The corresponding NCBI
RunInfo requests returned no rows. The ENA report request timed
out, so its availability remains unverified. These results leave
the study run, loaded sequencing primer, and acquired cycle count
unassigned. No sequence reads were requested.
[Defining RAD-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC2557064/) ·
[NCBI query for the cited accession](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=SRA001825.1&retmode=json) ·
[NCBI RunInfo locator](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRA001825.1)

The defining Methods, “RAD library preparation,” place gel recovery of the 300–700 bp fraction before a separate dilution to 10 nM. The graph carries the conditional representative duplex through both steps, with historical dilution volume, solvent and acquisition configuration open.

### Distal end polishing and the first observed feature

The source names Quick Blunting after shearing and size selection.
The current E1201 description supports the selected blunt distal end
and a terminal 5′ phosphate. The private model carries that geometry
through column recovery before dA tailing. The exact historical lot
and the native shearing end sequence remain open.
[NEB Quick Blunting kit reference](https://www.neb.com/en-us/products/e1201-quick-blunting-kit)

Both source-primer extensions now verify the representative PCR
duplex displayed at amplification and retained through gel recovery.
The period reference primer starts at positions 1–4 of the selected
inline sample barcode, followed by the SbfI remnant. The source's
barcode-plus-26-base trimming remains an analysis boundary.


### Checkpoint 4360

The gel-recovered representative library precedes dilution and separate submission to the Genome Analyzer. The loaded historical primer and run cycles remain unresolved.

The second gel selection follows PCR and separates the 300–700 bp slice from the out-of-range material before MinElute recovery. The Solexa regional primer view uses the same submitted material from the graph. See Baird et al., Methods, “Library Preparation and Sequencing.” SRA001825.1 identifies the submission. A matching original run could not be verified and no reads were sampled in this review.

### Multiplexed DNA before shearing

The selected SbfI preparation joins the other independently P1-barcoded
genomic samples before random shearing. The pooled view keeps those sample
contributions separate. The sheared mixture includes candidate fragments
with and without retained P1. The source does not assign individual genomic
sequences or the historical run configuration.
[Published RAD library Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC2557064/)

## Restoration review — 2026-12-20

🟢 Re-read the published PMC2557064 Methods (line 141, RAD library preparation and sequencing), Results line 72 with Figure 1, and the Discussion. The article lists no Supporting Information. Sequencing is described only as "Illumina Solexa protocols were followed for sequencing" on a Genome Analyzer.

🟡 Under the 2026-12-20 standard-chemistry rule the period Illumina genomic Read 1 primer is drawn as inferred on the final library without an exact historical protocol revision. It reads the inline barcode first, then the SbfI remnant.

🔴 The cited archive submission SRA001825.1 returns no record in NCBI SRA (E-utilities) and a 404 from the ENA browser API. No stickleback read runs made public before 2010 were found in ENA. No matched run configuration could therefore be checked, and no reads were sampled. The acquired cycle count and run assignment are unassigned study values and are shown as open on the page.

The graph's `historical_readout` item is covered as `excluded` with this review as its reason. The page carries the finished-schematic marker, uses the graph-derived route, and places the readout after the workflow. Heat inactivation, ligation time and shearing size are reaction conditions rather than step labels.
