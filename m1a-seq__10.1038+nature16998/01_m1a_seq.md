# m1A-seq

Dominissini et al.(2016), *The dynamic N1-methyladenosine methylome in eukaryotic messenger RNA*. DOI https://doi.org/10.1038/nature16998 .

## Sources and version

🟢 Published SI MOESM118 Notes1–3 pp1–2 inspected first, especially Note2 preparation/control logic and Note3 approximate trough resolution. Associated accepted manuscript PMC4842015 is explicitly identified by provenance72; Methods144/160 and mismatch analysis184 inspected for scoped procedural detail. The main published Methods were not independently reconciled with this manuscript. Its procedures are AM-qualified, not silently promoted to VOR facts. The publisher-mirrored published SI is distinct from the gated NIHMS supplement route. Mandatory full-bundle oligo scraper run, no sequences found in the selected bundle; this is not an absence conclusion.

## Source-owned chemistry

🟢 Published SI Note2 establishes RNA-fragment immunoprecipitation, competitive elution using free m1A mononucleoside, then the alkaline m1A→m6A rearrangement control before RT. This is partial rearrangement and reduces stops/mismatch signatures; RNA m1A is rearranged, not removed or deleted from RNA. The source also describes native readthrough with mismatches. Peak centers/troughs approximate positions; a source trough is not guaranteed to identify an exact single chemical residue.

🟢 Associated AM Methods160: fragmentation70°C15min followed by RNA Clean&Concentrator column; anti-m1A pre-coupled ProteinG Dynabeads3h4°C. Two alternative elutions are stated: ProteinaseK/TRIZOL/ethanol, or free-mononucleoside competitive elution. The default graph selects the competitive route, retaining residual bead-associated material. The private model also exposes the separate protease route described below.

The AM rearranges input/IP fragments in50mMNa2CO3/2mMEDTApH10.4,1h at50°C or60°C alternatives; no single temperature is assigned to every library. Column cleanup follows. Historical NEBNext Ultra RNA Library Prep for Illumina supplies first-strand/library processing, but exact edition/internal strand steps/oligos remain unassembled. AM readout names HiSeq2500/TruSeqSRv3; exact cycle count/index/run-primer geometry remains unreviewed. Whole-mRNA expression and PARS/ribosome analyses in the same article are separate experiments, not extra operations in this library.

🟡 The selected-site local `dimroth(positions)` transforms m1A to m6A at caller-specified residues. It keeps the modified methylated nucleotide, coordinate count and untreated template identity. Complementary firstDNA is derived separately; native m1A readthrough requires an explicit caller-selected copying outcome. It does not encode a universal mutation distribution or complete conversion.

## Boundary and lineage

Distinct from Li2016 m1A-ID-seq demethylation/AMV comparison. Published SI explicitly calls m1A-seq modeled after m6A-seq, supporting an explicit component-strategy lineage to the cited m6A-seq predecessor, not inheritance of all adapters/end chemistry or a later kit edition. That predecessor and historical kit originals remain deferred. Main VOR applicability, exact full library geometry and controls remain open; no absence claim or finished schematic.

## Bounded publication follow-up (2026-10-30)

The required `pending_historical_kit` and `pending_vor` items remain uncovered. Associated-manuscript Methods160 and published SI Note2 are separate authorities: they support fragmentation, anti-m1A IP, competitive elution, partial Dimroth rearrangement and a historical NEBNext library handoff, but do not establish whole final-Methods or kit-edition equivalence. An opaque named kit output is not a waiver of the original requirements.

The limited private fix represents free m1A mononucleoside as an actual molecular competitive-elution reagent rather than a condition. It may remain with the RNA until a later physical cleanup; it is not covalent conversion of RNA. The historical kit likewise contributes physical molecular supplies, with its internal stock packaging, sequences and geometry unassigned. A literal reviewed subset covers the selected fragmentation/IP/elution and optional partial rearrangement only, deliberately leaving the full historical library handoff and final-version applicability unresolved.

The competitive and Proteinase K routes each use their own reagents and physical workups. Total-RNA and poly(A)-RNA inputs are alternatives rather than an invented pool. Alkaline treatment changes selected m1A residues to m6A without removing methyl groups or assuming complete conversion; no Li-method demethylation, AMV recipe or universal RT mismatch is imported. Source50°C/60°C alternatives are not called a publication error.

Only the same two closed originals were used, with no acquisition or expanded reading. Six focused checks and a temporary private graph render pass; no public builder or completion marker was added. Notes status remains a source-scope hold with no absence claim.

## Competitive elution follow-up

Published Supplementary Note 2 identifies free m1A as the competitor. The
graph now treats elution as an extraction with two outputs: recovered RNA
with possible competitor carryover and residual bead material with possible
retained RNA. The rearranged and native branches consume the recovered
fraction independently.

The historical [NEB E7530 protocol](https://www.neb.com/en/protocols/2014/05/23/protocol-for-use-with-nebnext-ultra-rna-library-prep-kit-for-illumina-e7530)
identifies a candidate library workflow for the named kit family. The
associated manuscript does not specify enough to assign that revision,
study adapter set or read-primer landing. No public reads were sampled.

## First-strand synthesis follow-up

The associated manuscript’s m1A-seq Methods name the NEBNext Ultra RNA
kit specifically at first-strand synthesis. Published Supplementary
Note 2 describes arrest and read-through in untreated and partially
rearranged RNA. Both graph branches now show that RT reaction, with
arrested and extended cDNA represented as separate outcomes and RNA
templates still present. The NEB E7530 manual v10.1_5/20, §3.1–3.2,
documents random priming for the kit family. It is a later reference,
so the historical study primer pool and its occupied sites remain
unassigned. The study describes prior RNA fragmentation. The model
does not add the reference guide’s fragmentation step a second time.
Subsequent strand preparation, adapters and sequencing-primer geometry
remain open. [Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4842015/) · [NEB E7530 §3](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7530.pdf?rev=071d46347b5c4d1aa116f27abd8f1d22#page=20)

## Cited capture and elution workup

The [2013 m6A-seq procedure, steps 18–25](https://doi.org/10.1038/nprot.2012.148)
retains the initial IP supernatant for quality control, washes the beads, and
combines fractions from repeated competitive elution before recovering RNA.
The 2016 manuscript changes the antibody and beads and names free m1A as the
competitor for the selected route. The selected graph records the separated
supernatant with unresolved fate. The exact local wash and recovery schedule
still needs verification for the Protein G Dynabead preparation.

## Cited second-strand operation

The associated manuscript's m1A-seq Methods explicitly cite the 2013 m6A-seq
protocol as reference 51. The predecessor's library-design section on p. 179
and steps 26–27 describe starting from first-strand synthesis on already
fragmented RNA, then second-strand synthesis, DNA end preparation, adapter
ligation and PCR. The 2016 manuscript changes the named first-strand kit to
NEBNext Ultra RNA. The 2013 Illumina kits, kit-specific reagents and acquisition
settings cannot be assigned to the later study on this basis.
[2013 procedural original](https://www.researchgate.net/publication/234047734_Transcriptome-wide_mapping_of_N6-methyladenosine_by_m6A-seq_based_on_immunocapturing_and_massively_parallel_sequencing)
[2016 associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4842015/)

🟡 Both private branches now show the inferred second-strand operation yielding
a selected duplex cDNA interval. The paired placeholder leaves copy endpoints
and sequence open. The drawing makes no assignment of RNA fate or kit stock,
and the study-specific end preparation, adapter and PCR chemistry and final
published Methods remain open. No sequencing reads were sampled.

## Proteinase K elution alternative

Associated accepted-manuscript Methods line 160 specifies an alternative to
competitive elution. The private graph can select `elution_method='proteinase_k'`
independently of the rearrangement setting. Proteinase K digests the
antibody complexes at 37 °C, the supernatant is collected, RNA is extracted
with TRIzol and recovered by ethanol precipitation. Each workup consumes the
recovered fraction from the previous step. The procedure does not assign a
specific fate to the residual bead material. The branch models the
manuscript route; published Supplementary Note 2 specifically discusses
competitive elution. Sample-level route assignments, exact recovery details
and applicability to the final published Methods remain open.

## Conditional cDNA end preparation

The cited 2013 workflow places end preparation after second-strand
synthesis. The later NEBNext Ultra RNA E7530 manual v10.1 (May 2020),
§§3.3–3.4, gives a kit-family example in which purified duplex cDNA
enters end preparation. The manufacturer's E7530 protocol specifies
dA-tailing. The private page shows these two stages and the opposing
3′ dA overhangs as a conditional geometry. The insert stays symbolic,
and the study-specific implementation, adapter and PCR contacts remain
open. The single-base overhangs alone do not satisfy the visible sequence
publication threshold.
[Original E7530 manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7530.pdf?hash=ADE32B2F124ADC2587869B2DAAF1094F&rev=071d46347b5c4d1aa116f27abd8f1d22#page=22) · [Manufacturer end-prep protocol](https://www.neb.com/en/protocols/perform-end-repair-da-tail-of-cdna-library-e7530)

## Conditional adapter ligation and USER treatment

The E7530 comparator manual places Illumina adapter ligation after dA
tailing and USER treatment before size cleanup and PCR. The schematic
shows the inferred compatible 3′ dT end and the separate USER step.
The associated m1A-seq Methods name the NEBNext Ultra kit for
first-strand cDNA synthesis. The downstream comparator is conditional
because the study's adapter stock and exact finishing procedure
remain unassigned.
[NEBNext Ultra E7530 manual, §3.5](https://www.neb.com/-/media/nebus/files/manuals/manuale7530.pdf),
[Associated m1A-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4842015/)

🟢 The associated accepted manuscript specifies 10 pM template per sample for cluster generation with the TruSeq SR Cluster Kit v3, followed by HiSeq 2500 sequencing using TruSeq SBS v3-HS and the TruSeq Multiplex Sequencing Primer Kit. The private schematic places this loading preparation after the unresolved library finishing step. Applicability to the final published Methods and complete geometry remain open.

## Study-specific kit and instrument records

The submitter's HeLa mRNA IP and input replicate B GEO records explicitly name the NEBNext Ultra RNA kit, catalogue 7530, and list HiSeq 2000. The associated manuscript's m1A-seq Methods instead state HiSeq 2500 for the reported method. The available evidence does not establish a single instrument for every study sample or identify the original kit revision, installed sequencing primer, or read cycles for these archive records. No reads were sampled. [HeLa IP record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1782890). [HeLa input record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1782891). [Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4842015/).

## Conditional library enrichment and recovery

The E7530 kit-family comparator now continues from opened adapters through bead purification, enrichment PCR and final recovery. The compatible multiplex-oligo manual prints the universal primer, including its terminal phosphorothioate bond. Its bases are visible on the selected conditional PCR descendant. The study's historical oligo set, native primer contacts, exact opposite end and acquisition layout remain open. [E7530 manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7530.pdf#page=17). [NEB multiplex oligo table](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335_e7500_-e7710_e7730.pdf#page=5).

Published workbooks MOESM119 and MOESM120 provide human and mouse methylation-peak results. Their coordinate and cell fields were checked as downstream outcomes. The publisher page still did not provide the detailed final library Methods on the attempted route. [Version of record](https://www.nature.com/articles/nature16998)

### Checkpoint 3720 source follow-up

Publisher workbooks MOESM121–123 distinguish the yeast outputs, the human HeLa and HepG2 sample and read summaries, and the HepG2 mutation calls. The identity and occupied contacts of the historical library oligos remain open. [Published supplementary workbooks](https://www.nature.com/articles/nature16998#Sec20)

### Checkpoint 3760 source follow-up

NCBI RunInfo links the published series GSE70485 to the HeLa mRNA IP and input replicate B runs, SRR2086046 and SRR2086047. Both list single-end HiSeq 2000. Per-read statistics show one fixed 50-base deposited read per spot for both. The archive descriptions name competitive elution, Dimroth rearrangement and kit 7530. The study's original cycles and occupied sequencing primer remain open. No reads were sampled. [Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE70485) · [IP archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR2086046&rettype=full&retmode=xml) · [Input archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR2086047&rettype=full&retmode=xml)

### Checkpoint 3780 source follow-up

Section 3.6.1 of the E7530 kit-family reference adds nuclease-free water to the completed ligation mixture before the AMPure step. The private workflow now carries that diluted preparation into the beads before enrichment. This follows the documented later comparator revision; the historical study’s preparation remains open. [NEB E7530 manual v10.1 §3.6](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7530.pdf#page=24)

## Successive primer contacts in the NEBNext reference

The conditional USER-opened strand retains the two printed vendor adapter
arms through cleanup. In that reference, the fixed indexed PCR arm
pairs across the ligation-derived dA and opened READ2-side arm. The
universal primer then pairs on the opposite end of the first copy. The
study's selected adapter stock, index member and template occupancy
remain open.
[NEBNext Ultra RNA guide, §§3.5–3.7](https://www.neb.com/en-us/protocols/protocol-for-use-with-purified-mrna-or-ribosome-depleted-rna-e7530)


The preview carries the cluster-prepared library into the single-read acquisition described in the associated manuscript. The instrument difference between the manuscript and matched deposit remains visible. Final published Methods equivalence and exact kit revision remain unresolved.

## From the recovered RNA to the retained library

Published Supplementary Note 2 and Figure 1c distinguish chemical
rearrangement of the selected RNA from the later library copy.
The open route follows that RNA into an inferred NEBNext
kit-family library. It leaves 5′ end phosphorylation unassigned.
The HeLa IP and input replicate B runs each store one 50-base
read on HiSeq 2000, while the associated manuscript names HiSeq
2500. The archive lengths and instrument are confined to those
two records. Exact acquired cycles and historical preparation
geometry remain unresolved.
