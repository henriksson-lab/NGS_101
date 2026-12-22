# NOMe-seq — bulk defining implementation

Kelly et al., *Genome-wide mapping of nucleosome positioning and DNA methylation within individual DNA molecules*, Genome Research (2012), [defining article](https://doi.org/10.1101/gr.143008.112).

## Sources inspected

🟢 Published original PMC3514679, DOI and printed Genome Research identity checked. The manifest records an open-access publisher article, not an author manuscript. Read Results on context interpretation (JATS55–75), Methods “Nucleosome footprinting” (119), “Library construction and sequencing” (123), and alignment/context/read filtering (127–135), plus the identities of the directly cited preparative predecessors in its reference list.

The mandatory primer scraper ran on both extracted main-article representations and returned no long oligos. That is not an absence conclusion. The source explicitly states locus-specific PCR primers are available upon request; those locus-specific cloning assays are not this whole-genome library. The exact whole-genome library polymers remain unassembled pending linked-source review.

The fetched Europe PMC supplementary zip contains only main-article JPG/GIF figures, not an inspected chemistry supplement. The publisher's supplemental-material index at `https://genome.cshlp.org/content/suppl/2012/10/04/gr.143008.112.DC1` returned HTTP403 through the standard declared fetcher. The original supplement checklist remains blocked; no specific unknown attachment is invented. See [retrieval manifest](ref/MANIFEST.md).

## What is measured

🟢 M.CviPI exposure marks accessible GpC cytosines, while cytosines at endogenous CpG sites provide a second signal. The native genomic molecule carries both signals. Accessibility is source-described biochemical interpretation, not a computed rate or a binary classifier of all nucleosome/protein occupancy.

🟢 The source separates GCH accessibility, HCG endogenous methylation and ambiguous GCGs; H means A/C/T. GCGs are excluded from its interpretation because either methylation origin can produce the same protected C readout. The main Results also reports limited off-target CCG methylation. Most analyses retain HCG including CCG; the within-read comparison instead uses WCG, where W means A/T. The model does not silently impose one universal exclusion rule on every source analysis.

🟡 The local `MethylatedReference` accepts explicit reference DNA and caller-supplied endogenous/added m5C positions. It validates cytosine coordinates and distinguishes GCH, WCG, ambiguous GCG and source-qualified CCG off-target events. It does not assign methylation to every accessible motif or infer the origin from a sequencing C. Its selected idealized bisulfite reference contains physical U at unmodified C; newly copied DNA has T at that reference position. The helper is neither an efficiency simulator nor a complete modified-cytosine model. Its calculation fixtures are synthetic, not study molecules or source oligos.

## Source IMR90 route

1. 🟢 Begin with isolated IMR90 nuclei. The article refers directly to Miranda et al.2010 for nuclear isolation; that original remains unreviewed.
2. 🟢 Incubate with the first M.CviPI/SAM dose, then add the fresh enzyme/SAM boost. These are separate timed source operations, not a single inferred equivalent incubation. SAM is a molecular methyl donor, distinct from the enzyme catalyst. The graph keeps marked and unmarked populations and unassigned carryover; it predicts no occupancy or labeling fractions.
3. 🟢 Stop the reaction and extract DNA. Exact source stop/extraction chemistry remains unassembled. Physical extraction fractions are separated without assigning quantitative recovery or perfect removal of a particular molecular species.
4. 🟢 Fragment extracted DNA, end-repair with the source Epicentre reagents, and ligate methylated Illumina adapters **before** bisulfite conversion. The fragmenting mechanism, historical adapters and exact ligation-ready ends remain unreviewed; neither a sonication method nor a newer adapter recipe is substituted.
5. 🟢 Apply the named Zymo EZ DNA Methylation kit, then PCR. The private schematic shows the kit-family reference workup described below. The exact study edition and format remain open. Physical U, protected selected m5C and newly copied DNA C/T are distinguished.

This private graph follows the source operations but retains unresolved molecular relations and an uncovered linked-source inventory item. It has no finished-protocol marker and remains notes-only.

## Readout

🟢 The Methods report {{= nome.REPORTED_READ1_BASES }}-base single-end HiSeq 2000 reads for IMR90. The matching archive runs report mean spot lengths of 95 or 105 bases, so the programmed cycles remain open. The glioblastoma samples had separate paired-end runs. Run-primer landing sites, sample indexes, and complete final-library strands remain unassembled.

Context filtering, genotype-strand checks, duplicate collapsing, trimming nonconverted read ends and genomic alignment are computational interpretation. They do not physically remove bases or genomic molecules from the preparation. The source's same-molecule interpretation does not make the bulk preparation a physically single-cell protocol.

## Deferred sources and questions

- Publisher supplemental originals behind the identified index, including the actual condition and off-target evidence panels. No attachment identity is guessed from the failed index.
- Miranda2010 nuclear isolation/single-promoter assay, DOI10.1002/0471142727.mb2117s89.
- Directly cited library predecessors Lister2009, Kelly2010 (DOI10.1016/j.molcel.2010.08.026) and Berman2012 (DOI10.1038/ng.969), plus exact historical reagent manuals. These citations do not authorize constructor reuse or prove identical adapters across protocols.
- Full oligo/end/library/read geometry, residual modified-base classes, source workups and an independent original/linked-material pass. No confirmed missing-information claim has been accepted.

## 2026-10-30 bounded publication review: source hold

Reinspected the published main PMC3514679, Methods115–133 and direct bibliography identities. The mandatory bundle scraper returned zero hits; this does not establish absent oligos. The selected IMR90 route is two fresh M.CviPI/SAM doses (200U/7.5min then100U/7.5min), 5µgDNA library input and HiSeq2000 SE76. Separate GBM PE50/100 runs and computational processing are not folded into that physical route.

The required `linked_source_boundaries` item remains unaccounted. Main Methods explicitly delegates nuclear isolation to Miranda2010 (10.1002/0471142727.mb2117s89) and library construction to Lister2009 (10.1038/nature08514), Kelly2010 (10.1016/j.molcel.2010.08.026) and Berman2012 (10.1038/ng.969); these are actual directly cited originals, not inferred shared recipes, and were not followed in this capped pass. The actual published supplemental index at `https://genome.cshlp.org/content/suppl/2012/10/04/gr.143008.112.DC1` has a previous manifest HTTP403 and was not retried. The cached EuropePMC supplementary ZIP contains ten representations of main-article figures, so it does not close that publisher-index obligation. No unavailable guide or chemistry absence is invented.

The previously omitted `library` inventory leaf is now covered because main Methods123 directly describes the PCR-amplified sequenced DNA library. This bookkeeping fix does not establish whole historical adapter/end/run geometry or remove the required source item. Eight existing checks pass and the gate retains its source-boundary failure; chemistry has eleven unresolved relations and no contradiction. No public page promotion or complete review is claimed.

## Delegated library-method follow-up

The [Lister 2009 published article](https://www.nature.com/articles/nature08514)
describes the MethylC-Seq method in its Methods Summary. Its methylated adapter
ligation precedes gel purification, bisulfite conversion and PCR. The
[Ecker lab's Lister-linked single-end protocol](https://commonfund.nih.gov/sites/commonfund/files/MethylC-seq_library_preps_v1.pdf)
specifies Epicentre End-It repair, subsequent 3′ dA tailing and ligation of
methylated single-end adapters. That sequence of operations makes a cohesive
junction a concrete candidate for NOMe-seq. The Ecker protocol specifies a
different bisulfite kit, gel selection and named PCR conditions for its own
route. The selected NOMe-seq branch does not yet have evidence assigning all
those operations, a specific adapter stock or its primer sites.

The cited [Kelly 2010 article](https://pmc.ncbi.nlm.nih.gov/articles/PMC2947862/)
describes an immunoprecipitated DNA library in Methods, ChIP & ChIP-Seq, and
a separate single-promoter assay in M-SPA/GM-SPA. Neither section establishes
the adapter polymers for the NOMe-seq genomic library. The Kelly supplement,
Berman 2012 methods, and Miranda 2010 isolation procedure remain follow-up
sources. Public reads were not analyzed in this pass.

## Bisulfite workup before PCR

The defining Methods name the Zymo EZ DNA Methylation kit. The archived
D5001/D5002 manufacturer manual v1.2.2, Protocol steps 6–12, separates
column binding and washing from desulphonation and elution. Zymo's
bisulfite chemistry diagram distinguishes DNA uracil sulphonate after
deamination from the DNA uracil generated by alkali desulphonation.
The private graph now tracks those steps and routes the desulphonated
eluate to PCR. It keeps binding and wash fractions separate from the
retained preparation.

The model uses a spin-column reference for the named kit family. The
study's precise edition, format, conditions, and recovered product
distribution remain open. No reads were sampled.
[Archived Zymo manual](https://msimg.bioon.com/bionline/ewebeditor/uploadfile/200904/20090414114356327.pdf)
[Zymo chemistry, Figure 2](https://files.zymoresearch.com/posters/bisulfite_treatment_of_dna-_perfecting_the_deamination_of_cytosine_into_uracil.pdf)

The IMR90 Methods name Epicentre end repair before methylated adapter
ligation. Epicentre's period End-It manual supports a conditional
5′-phosphorylated blunt duplex. The private page carries that
reference geometry into the ligation boundary. The study's exact
reagent revision, any further end preparation, and the ligating
adapter strands remain open.
[Epicentre End-It manual, EPILIT153 Rev. A](https://studyres.com/doc/22634942/protocol-for-end-it%E2%84%A2-dna-end-repair-kit)


## Material passed into the IMR90 library preparation

The defining Methods specify 5 µg of extracted marked DNA as the
library input. The schematic allocates that mass before fragmentation and
leaves any remaining stock unresolved. It also tracks the explicitly
methylated adapter intervals after ligation, through bisulfite treatment
and column recovery, and into the PCR-derived library. The physical
junctions and complete oligo sequences remain unspecified.


## Opposite base in the directional library

Kelly et al. distinguish a bisulfite-C strand from the complementary
genotype-G strand. The schematic now shows the corresponding C:G pair
before conversion and the representative T:A and C:G daughter duplexes
after PCR. The intervening uracil-bearing DNA is drawn as a strand, with
no reconstructed native primer contact. The article discusses
adapter-adjacent reannealing as a possible source of incomplete
conversion. The cited Berman method supports methylated adapter
cytosines, but the inspected Methods do not identify their order or
exact NOMe-seq ligation geometry.

### Post-desulphonation recovery for PCR

Kelly et al. “Library construction and sequencing” names Zymo EZ DNA
Methylation before PCR. The archived D5001/D5002 manual v1.2.2, p. 5,
steps 11–12 separates two M-Wash rinses from recovery in M-Elution
Buffer. The reference graph now preserves desulphonated DNA on the
column through both washes and feeds the separate eluate to PCR.
The exact study kit format, edition, recovery and primer sites remain open.
[Zymo EZ DNA Methylation manual v1.2.2, p. 5](https://msimg.bioon.com/bionline/ewebeditor/uploadfile/200904/20090414114356327.pdf#page=6)

## Conditional MethylC-seq end preparation

The defining NOMe-seq Methods cite Lister et al. 2009 for library preparation and report Epicentre end repair followed by methylated Illumina adapter ligation. The Ecker lab’s MethylC-seq v1 procedure, which explicitly cites Lister, places Klenow exonuclease-minus and dATP between those steps. The private model places that dA intermediate in a conditional reference view. The reported NOMe-seq ligation receives the end-repaired preparation, with any intervening tailing and the occupied adapter end unresolved. The exact NOMe-seq reagent version, adapter order and actual ligation junction remain open. The reference's HGS conversion and library size-selection conditions do not establish the settings for the NOMe-seq Zymo workflow. [Lister et al. 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2857523/) · [Ecker lab MethylC-seq v1 procedure](https://commonfund.nih.gov/sites/g/files/mnhszr341/files/MethylC-seq_library_preps_v1.pdf)

Published Library construction and sequencing (PMC3514679 JATS line 123)
places Illumina cluster generation between PCR and the 76-cycle single-end
IMR90 acquisition. The private graph now distinguishes the amplified
input library from the material presented to the sequencer. The exact
historical clustering instructions and flow-cell contacts remain open.
The cited Miranda et al. 2010 publisher page did not expose the relevant
isolation procedure during this pass.

The period Illumina cBot guide provides a reference for flow-cell
capture of denatured DNA followed by bridge amplification. The private
IMR90 workflow shows these transitions as inferred. The exact study
clustering kit, surface contacts and run-primer assignment remain open.
[Illumina cBot User Guide 15006165 Rev C, Appendix A](https://manualzz.com/doc/30599964/illumina-cbot-user-guide)

### Matched archival IMR90 library

GSM1001125 in GSE40770 gives the IMR90 preparation and lists NP-40
extraction followed by pelleting the nuclei. It names the methylated
Illumina adapter stock ME-100-0010 and reports recovery of the 200–500 bp
library fraction after amplification. The graph now shows the nuclei pellet
and this final gel recovery. The cited GSE21823 series is the separate
IMR90 MNase-seq comparison. The NOMe-seq experiment SRX186031
links 13 HiSeq 2000 single-end runs, SRR567398–SRR567410, with
95- or 105-base average spot lengths versus the defining Methods’ 76-base
acquisition description. Neither source identifies the exact study primer
sites, acquired cycle mask, or complete stock oligos. No reads were sampled.

[GEO GSM1001125](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1001125) · [GEO GSE21823](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21823) · [NCBI RunInfo SRX186031](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX186031)

The chemical panels illustrate the paper’s reported GCG context around the selected cytosine. The displayed trinucleotide represents a context class with ambiguous methylation origin, with no assigned genomic locus.

### Checkpoint 4020 source follow-up

The exact IMR90 GEO preparation lists Covaris fragmentation to about 150 bp and then 5 µg for end repair. The published Methods list fragmentation to about 200 bp within library preparation from 5 µg. The model preserves the published design and records the sample-specific source values alongside it, without assigning an exact cut distribution or assuming a different resulting library stock. [Published library Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3514679/) [GEO GSM1001125](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1001125)

### IMR90 alignment and variant checking

The original Sequence alignment and extraction of CG and GC methylation levels section applies MAQ bisulfite alignment on hg18, a mapping-quality filter and duplicate-start exclusion to IMR90. The bisulfite C/T strand contributes the conversion state. The genotype G strand contributes the variant check. The separate paired-end GBM pipeline is outside the selected branch. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3514679/)


The selected IMR90 route now separates the reported single-end HiSeq 2000 acquisition from the conditional cBot cluster-generation reference. The deposited spot-length metadata still leave the original cycle mask and primer assignments unresolved. [IMR90 GSM1001125](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1001125)

## Official IMR90 archive record

The published sequencing Methods gives 76 bases for the IMR90 single-end
schedule. The exact GEO sample GSM1001125 resolves to SRX186031. Its official
RunInfo lists thirteen HiSeq 2000 single-end runs. The experiment’s
SRA `Statistics/Read` entries show one populated read per spot and
zero length standard deviation for each run. SRR567398 and
SRR567403–SRR567407 store 95 bases. SRR567399–SRR567402 and
SRR567408–SRR567410 store 105 bases. These are fixed deposited
lengths. The metadata cannot resolve the difference from the paper’s
76-base acquisition description or identify a sequencing primer. No reads
were sampled while linked originals remain open.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC3514679/)
[Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX186031)
[Official SRX186031 archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX186031&rettype=full&retmode=xml)

## Source status, 2026-12-21

The publisher Supplemental Material (genome.cshlp.org, Cloudflare challenge) and the delegated nuclear-isolation protocol of Miranda et al. 2010 (https://doi.org/10.1002/0471142727.mb2117s89) remain unread. The Europe PMC supplementary archive holds only figure images. The page stays disabled.
