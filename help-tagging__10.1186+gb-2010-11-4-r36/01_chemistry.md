# HELP-tagging: published EcoP15I / T7 selection library

Suzuki et al., *Optimized design and data analysis of tag-based cytosine methylation assays*, Genome Biology11:R36 (2010), DOI[10.1186/gb-2010-11-4-r36](https://doi.org/10.1186/gb-2010-11-4-r36).

Private incomplete operational graph in `tools/chem.py`. This bounded pass establishes selected source operations and actual oligo inventory, not full source completeness or accepted missing information.

## Sources read

🟢 Published PMC2884539 article (original title/DOI and publication status verified), Methods103–111 and Results37–51/Fig1; published Additional file1, TableS9 (convertedtext107474–107501), original page218 rendered and inspected. PDF and JATS are the same article, not independent sources. Mandatory scraper returned37candidates in two sequence-positive files. Large SI result tables, other validation primers and every linked historical component original were not exhaustively reviewed.

## Distinct molecular preparation

🟢 Main Results37–51 explicitly distinguishes this assay from MSCC: EcoP15I produces longer flanking tags, and the added AE T7-promoter→IVT→RT route selects against unwanted single-adapter products without the MSCC gel-extraction step. This is an actual library change, not merely substituting an enzyme or normalizing counts. HpaII/MspI are separate source channels of one method.

🟢 Source5µgH1/WA01 genomicDNA is digested in separate200µl HpaII or MspI reactions, then phenol/chloroform extracted and ethanol precipitated.3µg HpaII or1µg MspI digestedDNA feeds AE Quickligation; unused digest is an independent fraction with unresolved fate. AE ligation→AMPure→EcoP15I→end repair→single3′dA→AS Quickligation→MinElute→MEGAshortscript T7IVT→RNeasy→SuperScriptIII first-strandRT→18cyclePCR→QIAquick follows the printed order.

No discarded EcoP15I daughterDNA is inferred immediately on cleavage. IVT creates RNA while physical DNA templates and AS-AS molecules remain in the reaction; transcription preference is not physical waste removal. RNeasy's exact DNA/RNA/remnant partition stays unassembled. RT produces newDNA with originalRNA/unextended primers/reagents retained; no unstated RNA-hydrolysis reaction is inserted. Source end-repair and dA-tailing enzyme identities/conditions are not supplied by another method or a modern kit.

## Exact source oligos

🟢 Original TableS9 uses lowercase to denote T7 sequence, bold for EcoP15I sequence, `p` for phosphorylation and `x` for a phosphorothioate bond:

- AS1 `5′-ACACTCTTTCCCTACACGACGCTCTTCCGATC-x-T`.
- AS2 `5′-p-GATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT`.
- AE1 `5′-AcagtaatacgactcactatagggagaaggctCAAGCAGAAGACGGCATACGACAGCAG`.
- AE2 `5′-p-CGCTGCTGTCGTATGCCGTCTTCTGCTTGagccttctccctatagtgagtcgtattactg`.
- PCR PS `5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`.
- PCR PE `5′-CAAGCAGAAGACGGCATACGACAGCAG`.
- Sequencing PSeq `5′-ACACTCTTTCCCTACACGACGCTCTTCCGATCT`.

Actual terminalT remains part of AS1; the phosphorothioate is the bond before it, not a replacement base. AS2/AE2 carry printed5′phosphates. No5′phosphate is asserted for the unmarked strands. Canonical fixed bodies are imported where identical; custom AE/PE source sequence is not silently replaced with canonicalP7. No random segment is assigned UMI or sample-index meaning.

🟡 Local caller-explicit IVT/RT reference functions distinguish a DNA template from a newly synthesized RNA complement and the next complementaryDNA copy. Their coordinate/primer registers are explicitly supplied and inferred, not an assigned operational T7 start or RT primer. Full adapter/genomic ligation, IVT start/end, RT and PCR backbone geometry remain unassembled despite knowing the oligo inventory.

## Acquisition, lineage and deferred scope

🟢 Source GenomeAnalyzer36bp single-end acquisition;27nt flanking tags and CG/EcoP15I motif filtering are source readout expectations and downstream computation, not fixed enzyme-coordinate or perfect-yield predictions. HpaII/MspI normalization does not chemically rewrite native genomic cytosines.

Explicit conceptual/component predecessor: existing MSCC (Ball2009), cited in main35–37 and Fig1/Results47–51, motivates restriction-generated ends/adapter-installed distal cutter and tag counting. The HELP library changes the cutter and adds T7IVT/RT; no MSCC constructor or whole recipe is imported, and no adapter or chemistry equality is asserted. Earlier microarrayHELP and the actual historical MEGAshortscript/SuperScriptIII/end-repair component originals remain deferred after this two-original capped pass. This is ordinary unreviewed scope, not proof information is absent.

## First-strand PCR template

Table S9 places the PE sequence downstream of the T7 promoter in AE_1. A representative cDNA copied from the AE–insert–AS transcript therefore contains a complementary PE interval. The diagram shows that local contact in the first-strand preparation while leaving RT initiation, the opposite PCR contact, and complete amplicon open.

## Conditional PS contact and read primer

The defining Methods state that first-strand cDNA enters PCR
after SuperScript III. In a reference where RT retains the
complete AS-side interval, the PE primer copies across that
interval. The printed PS primer then pairs through its terminal
33 bases, including the base opposite the added dA. The printed
PSeq primer pairs to the resulting representative amplicon
beside the tag. The study reports a 36-base single-end genomic
read. The actual RT primer, its endpoint and the population of
complete products remain unresolved. No reads were sampled.
[Defining HELP-tagging Methods and Table S9](https://pmc.ncbi.nlm.nih.gov/articles/PMC2884539/)

```
{{scene: chem.opposite_pcr_contact_reference()}}
```

### Inferred molecular continuity

🟡 The post-promoter AE-derived RNA sequence is shown with physical U separately from retained original DNA. The inferred PE-founded DNA now stays visible through cleanup and the library handoff in both source channels. Exact T7 start, AS-side initiation and full library contacts remain unresolved. Historical cDNA-kit scope must be checked before raw read sampling.

## Read layout compared with the analysis window

The Results describe a 36-base single-end Illumina read. Bioinformatic
analysis states that the GA IIx run used four lanes, three for MspI
technical replicates. The authors masked trailing adapter sequence
where detected and realigned bases 2–28 for those reads. The 27-base
window is a processing choice. The digest channels remain independent
libraries. The graph keeps the extraction and ethanol recovery before
their separate library allocations. No reads were sampled.
[Defining article, Results and Bioinformatic analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC2884539/)

## The AS-bearing RNA and library size

Figure 1 shows productive T7 transcription through the genomic tag into
the AS adapter. The preview uses the Table S9 AE and AS orders to infer the
copied adapter intervals. The original paired DNA and newly made RNA are
shown separately in the IVT product. RNeasy feeds the recovered RNA to RT,
with unknown cleanup carryover and transcript start and end. The sequencing
handoff includes the listed PSeq oligo. Its occupied native site remains open.

The authors report a 125-bp library band. The conditional two-primer
example above spans 112 bases with a 27-base genomic insert. The reported
band leaves the complete product structure unresolved. The period
Invitrogen SuperScript III first-strand manual 18080051.pps, dated 3 October
2003, documents alternative priming modes. The study gives the kit family
and no catalog or primer assignment. The native RT initiation, the exact
end-repair treatment, and the complete library remain unassigned. No raw
reads were sampled. [Defining article, Figure 1 and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC2884539/) · [Invitrogen first-strand manual, pp. 1–2](https://www.patellab.net/wp-content/uploads/2014/02/Invitrogen-SuperScript-III.pdf)

## Conditional PS and PSeq registers

The 3′ end of the printed PS primer pairs across 33 bases of the inferred
AS-bearing RNA, including the RNA base copied from the added dA. The period
SuperScript III manual includes a PCR primer as one option for sequence-specific
RT. This supports checking PS as a candidate. The study leaves its actual RT
primer unassigned. On the computed library reference, the printed PSeq order
pairs to the complementary PS-derived interval and reads into the genomic tag.

The conditional model uses the 58-base PS, a 27-base genomic insert and the
27-base PE primer. It therefore spans 112 bases. If the reported 125-bp band
has both whole primer bodies at its ends, it would require 40 bases between
them. The reported size does not locate the difference or identify the loaded
PSeq register or RT primer. The mapped 27-base window remains a separate
analysis setting. No reads were sampled. [Published Figure 1, Methods and Table S9](https://pmc.ncbi.nlm.nih.gov/articles/PMC2884539/) · [Invitrogen kit-family guide, Primers](https://www.patellab.net/wp-content/uploads/2014/02/Invitrogen-SuperScript-III.pdf#page=2)

## Publication review, 2026-12-21

🟡 The study does not name its RT primer. PS and PSeq are the only Table S9 oligos
whose 3′ ends pair with the AS end of the transcript; PS is drawn as the inferred
sequence-specific RT primer (the SuperScript III guide allows gene-specific
priming). Either choice gives the same PE/PS amplicon after PCR. The T7 transcript
is drawn from the standard class III promoter printed in AE1, starting GGGAGAAGGCU,
and run-off ends at the AS2 3′ end. The finished library is PE–tag–A–AS2 with the
P5 complement from PS: 112 bp with a 27-bp tag, against the reported ~125-bp band;
the gel size does not locate the difference. 🔴 The actual RT primer and the
end-repair/dA-tailing reagent stocks are not published; neither changes the drawn ends.
