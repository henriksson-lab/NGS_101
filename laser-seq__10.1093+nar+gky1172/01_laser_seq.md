# LASER-Seq

Zinshteyn et al., *Assaying RNA structure with LASER-Seq*. DOI https://doi.org/10.1093/nar/gky1172 . Published online2018-11-22; issue2019. LASER-Seq RT-stop and LASER-MaP are branches of this one method.

## Sources and chemistry

🟢 Published VOR PMC6326810 main introduction/Fig1 and Methods52–80, original published TableS1 workbook and SI FigureS1–S8 captions were inspected. Mandatory bundle scraper reviewed all three text sources and original modification strings. No preprint substitute or missing-information conclusion.

NAz photochemistry produces covalent A/G C8 adducts. The model requires explicit actual purine sites; it does not predict accessibility, site occupancy, structure, mutation frequency or a deterministic copying response. Physical RNA bases/adducts remain distinct from source-selected DNA substitutions and RT-stop classes. Conditional stop copying returns the complementary3′-side RNA interval without declaring the modified base itself converted.

The in-vitro E.coli and yeast ribosome routes and K562 in-cell route retain their distinct conditions; no DMS/SHAPE control chemistry is borrowed. E.coli NAz reaction contains2µl300mMNAz in25µl, incubates5min37°C then3minUV. Yeast uses2.5µl3MNAz/25µl and3minUV after25°C incubation. K562 uses300mMNAz and1or3minUV, then Trizol/DirectZol extraction with DNase omitted. In-vitro reactions undergo physical isopropanol/PCA/chloroform/ethanol recovery. Opaque historical kit internals do not establish a perfect molecular partition.

## Library operations and physical constructs

Main76: ZnCl2 fragmentation10mM95°C5min, ice plus immediateEDTA20mM; ethanol recovery, denature95°C3min and10%ureaPAGE size selection (100–120bp relative to non-denatured DNA ladder), gel-elution/filter/isopropanol. T4PNK37°C1h has no ATP addition in the printed mixture; selected3′OH competence is reaction-derived, not a complete terminal distribution. Adenylated linker ligation uses truncatedRnl2 37°C3h, followed by isopropanol recovery.

🟢 TableS1 oBZ191: `/preA/CACTCGGGCACCAAGGA/ddC/`, purchased with5′phosphate then preadenylated in-house. **Terminal ddC is a cytidine nucleotide plus3′block**. The local molecule contains that C; processing80's `CACTCGGGCACCAAGGAC` is consistent with this nucleotide inventory. No discrepancy is asserted.

🟢 oBZ192: `/5Phos/AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGC/iSP18/CACTCA/iSp18/TTCAGACGTGTGCTCTTCCGATCTGTCCTTGGTGCCCGAGTG`. Both C18 spacers are distinct typed non-nucleotide backbone nodes. RT adds an explicitly unassigned RNA-derived DNA payload to the same ordered primer. The pre-hydrolysis RT mixture retains independent original-RNA and possible unextended-primer/enzyme/reagent companion rows; circularization retains all nodes and removes free-end topology. Calling exact_sequence on a spacer-containing backbone raises; no spacer-erased ordinary DNA circle is supplied to PCR. Circle-to-PCR traversal/polymerase behavior remains unassembled rather than inheriting an irCLIP mechanism from primer similarity.

E.coli RNA is split to TGIRTIII60°C1h or SSII/Mn2+42°C1h; other samples use SSII only. NaOH hydrolysis1µl5M95°C3min generates RNA remnants, followed by cDNA precipitation/denaturation/ureaPAGE. MaP isolates full-length cDNA; stop libraries isolate~20nt above primer to~20nt below full-length, including untreated controls. CircLigaseI60°C2h then80°C20min precedes8–12cyclePCR, gel purification and HiSeq2500SE50.

🟢 oBZ287 forward `AATGATACGGCGACCACCGAGATCTACAC`; source reverse primer family `CAAGCAGAAGACGGCATACGAGAT[index6]GTGACTGGAGTTCAGACGTGTGCTCTTCCG`, TableS1 rows6–29 specify actual sample-index candidates. A study member is not arbitrarily selected here. Source order/acquisition are retained through the endpoint, oBZ287 has a 20-base 3′ footprint on the first DNA block of the selected circle, ending immediately before the first spacer in the template’s 5′→3′ order. The PCR input carries the spacer-bearing circle through setup. The reverse primer’s matching interval sits in the same orientation as the original circular strand and could bind a complementary copy. The full copy path, index layout and spacer handling remain open and are labelled as such on the page.

## Lineage

Methods76 explicitly adapts library preparation from references22,23,31, not a whole imported family recipe. These predecessors and NAz-synthesis reference 8 were reviewed for their delegated scope (see the 2026-12-20 review below). Similarities to other two-spacer RT primers alone establish no ancestry. Proposed mRNA rRNA-depletion/polyA-selection extension in Discussion is not inserted into actual ribosome/K562 source routes. No confirmed absence or two-reader absence audit.


## Bounded publication follow-up (2026-10-30)

Bounded corrections declare NAz/ZnCl2/EDTA/NaOH molecular contributions separately from source UV/temperature conditions and retain source precipitation-carrier material. EcoliRNA has separate selected RTbranch and companion allocation. SSII RNA and actual oBZ192 primer pass through the source65/55/45/42C annealing sequence before fresh6ulextensionmix; the same produced retained primer entersRT. Actual source RT enzyme/nucleotide/protective/buffer components and CircLigaseI/ATP/Mn-buffer components derive from their actual source preparations, not extra fresh doses. PCR is represented through completed source preparation components with actual forward/reverse classes, catalytic/nucleotide functions and supply provenance unassembled; no source-unverified fresh polymerase identity or commercial premix is inferred. FinalDNA loading leaves an untransferredstock. Both18atom spacers, terminalphysicalddC, RNA/remnant companions, RTstop/MaP distinctions and actualSE50 endpoint remain. At that time the predecessors item remained uncovered; it was discharged on 2026-12-20 (below). No circle-to-PCR spacer traversal recipe is asserted.

The Table S1 oBZ192 primer pairs over the full 18-base oBZ191 linker,
including its terminal dideoxycytidine. The display shows the local
SuperScript II annealing contact. The full reagent model retains both
upstream C18 spacers. The selected graph records the reported
single-end 50-base HiSeq 2500 acquisition.

```
{{scene: chem.rt_linker_contact()}}
```

## Reverse primer on a conditional copy

The Table S1 reverse primer family has a shared 20-base 3′ contact on the complement of the downstream oBZ192 DNA block. The computed reference copy starts at the oBZ287 contact, passes through the circularization junction and reaches that block before encountering the second C18 spacer. The graph shows the reverse-primer contact on this conditional copy, while actual PCR still receives the two-spacer circle. The study's index member, occupied sites, copy endpoints, polymerase behavior at either spacer and final sequencing primer positions remain open.

The cited McGlincy and Ingolia ribosome-profiling protocol describes the purpose of its own spacer in limiting rolling-circle amplification. Its RT and PCR primers differ from LASER-Seq's Table S1. This reference supports the design context. The two other cited library procedures remain open.
[McGlincy and Ingolia, Methods 2017, RT primer and library PCR sections](https://escholarship.org/content/qt3929m0fj/qt3929m0fj_noSplash_1b32fb59e52c2606d76060f8a72db3cf.pdf)

The published Methods and Table S1 support a selected ligation-competent
RNA 3′ hydroxyl joining the activated oBZ191 5′ end. The graph shows the
sealed RNA–linker junction and preserves the terminal ddC block through
isopropanol recovery. The RNA body and distribution of recovered ends
remain unassigned. The cited DMS-MaPseq library-generation section uses
its own fragmentation and reverse-transcription route; its oligos do
not specify the LASER-Seq linker or its contacts.
[DMS-MaPseq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5508988/)

## Conditional PCR product after gel purification

The private display derives a representative duplex from the two
Table S1 PCR primers. The reference requires a forward copy that crosses
the circle ligation junction and reaches the reverse-primer footprint,
followed by reverse extension to the forward-primer end. That path
bypasses both non-nucleotide spacers. The sample index member, observed
copy endpoints, product recovery, and sequencing-primer positions remain
open. The selected RNA-derived insert is shown as a placeholder with
unspecified length. [LASER-Seq Methods and Table S1](https://doi.org/10.1093/nar/gky1172)

The cited SHAPE-MaP fragmented-sample method instead describes
second-strand synthesis and ligation of adapters to double-stranded DNA.
It supplies no additional specification for the LASER-Seq circular cDNA
finishing steps. [SHAPE-MaP Methods](https://doi.org/10.1038/nmeth.3029)

### RNA and cDNA gel recovery

The published Library preparation section (PMC6326810, text line 76) places ethanol
precipitation before RNA denaturation and PAGE. The RNA size reference is a non-denatured
DNA ladder. After cutting the RNA gel section, the authors shredded the gel, eluted the
RNA into heated water, filtered the gel debris with a Spin-X column and precipitated the
RNA with isopropanol. The selected RNA pellet goes into the PNK mix.

After alkaline RNA hydrolysis, the authors precipitated the cDNA before denaturation
and PAGE. The gel interval differs between the mutation and RT-stop routes. The methods
refer back to the RNA gel extraction for recovery before the cDNA pellet is resuspended
in the CircLigase mix.

For the K562 route, the published Methods name Direct-zol after TRIzol
and omit DNase. The private model follows the manufacturer v1.0.5
reference for column loading, washing, and water elution, with the
study-era kit revision left open.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6326810/) ·
[Direct-zol v1.0.5 manual, p. 5](https://static1.squarespace.com/static/580e3c475016e191c523a0e2/t/5bee164f6d2a73433f3458dd/1542329935968/Direct-zol.pdf)

### Conditional Read 1 orientation

The standard TruSeq Read 1 primer matches the conditional two-primer
product across the copied RT-primer and oBZ287 intervals. It reads into
the insert, followed on the far side by the adapter motif the published
analysis trims at the 3′ end. The actual run oligo and native PCR
product boundaries remain open.
[Published Methods and Supplementary Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6326810/)

## Gel-purified sequencing stock

The published Library preparation Methods, page 47, report final PCR gel purification before HiSeq 2500 single-end 50 bp acquisition. The graph now preserves the library type from the amplified preparation through gel recovery and the sequencing allocation. The retained library population can still contain off-products. The source does not establish exact final-gel boundaries or the occupied primer contacts. [Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6326810/).

The published supplement ZIP contains the independently reviewed oligo workbook and figure document, plus Supplementary Tables S2 and S3. Those two tables contain bacterial protection outcomes and coordinate comparisons, outside the selected human library preparation. They do not resolve the human finishing chemistry.

GEO GSM3108543 identifies the one-minute K562 sample and links
SRX3988466. Its run SRR7057440 reports HiSeq 2500 single-end and a mean
of 50 bases per deposited spot, consistent with the final Methods.
The sequencing-primer position, index cycles and native finishing
contacts remain open. No reads were sampled.

[GEO GSM3108543](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3108543) · [NCBI RunInfo SRX3988466](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX3988466)

## Source review and publication readiness (2026-12-20)

🟢 Reference 8 (Feng et al., *Nat Chem Biol* 2018, 14:276; PMC6203945 author
manuscript, fetched through PMC Cloud) was read for the scope LASER-Seq
delegates to it (Methods line 52, "NAz was synthesized as in (8)"). Online
Methods direct the synthesis to Supplementary Note 1 (supplement 2), which
makes nicotinoyl azide from nicotinic acid via the oxalyl chloride acid
chloride and sodium azide. That fixes the reagent identity used by this
graph and adds no nucleic-acid library chemistry. The paper's own RNA
readout is radioactive primer extension, not the LASER-Seq library.

🟡 The K562 Zymo Direct-zol column is a standard vendor RNA extraction kit
used "following the manufacturer's directions ... omitting the DNase
treatment". Under the 2026-12-20 user decision on standard vendor chemistry,
the current manufacturer manual (v1.0.5) is used as an inferred description
of column loading, washing and elution; no exact historical revision is
required because the study does not modify the kit beyond the stated DNase
omission and the kit contributes no sequence.

🟡 The circle-to-PCR finishing geometry remains a labelled conditional
inference on the page: the forward contact on the circle, a reverse-primer
contact on a conditional copy and the resulting two-primer duplex. The study
index member, copy endpoints, polymerase behaviour at the C18 spacers and
the as-run sequencing-primer register stay open and are stated where they
apply. With refs. 8, 22, 23 and 31 reviewed, the `predecessors` source item
is covered and the selected K562 LASER-MaP graph is publishable.
