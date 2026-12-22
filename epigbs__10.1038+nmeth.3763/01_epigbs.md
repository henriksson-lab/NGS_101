# epiGBS

van Gurp et al., *epiGBS: reference-free reduced representation bisulfite sequencing*, Nature Methods13,322–324(2016), [DOI10.1038/nmeth.3763](https://doi.org/10.1038/nmeth.3763).

This is a capped source-qualified preparative note/private incomplete graph, not a finished schematic or an accepted missing-information audit. The defining main Methods were not obtained. No earlier GBS constructor is imported.

🟢 Published Supplementary Figures MOESM158, FigS1 originalp1 and captionp1–2, FigS3p4 and FigS9p11 were inspected. Both FigS1 and FigS9 were rendered from the original PDF: image-based oligo rows have no bases in the text extraction. The mandatory scraper initially returned zero hits; that did not establish absent sequences. Supplementary sample-description workbook MOESM159 Species_level header/first sample rows were inspected only for its actual identity/scope. Other result workbooks remain uninspected, not declared chemically irrelevant after a full audit.

🟢 FigS1 attributes adapter design to Elshire2011GBS and explicitly distinguishes child B-adapter barcodes. It shows methylated complementary ordering oligos, unphosphorylated adapters, PstI-compatible TGCA cohesive ends and historical Illumina paired-end PCR primers. The local model selects A1/B1 `AACT` as inventory components only; no study sample, well, pooling ratio or frequency is assigned. A-barcode lengths vary4–6nt, B barcodes shown are4nt. They are sample identifiers, not UMIs. The Csp6I branch uses AT overhangs and its own listed barcodes; it remains within this protocol, outside the selected PstI model.

Every C in the source ordering oligos is 5-methyl-C, including barcode and cohesive-end C. Sequence spelling alone does not express that chemistry; graph inputs retain a separate typed methylated-adapter inventory. FigS1b full strand equations, all5′→3′, are:

- A top: canonical Read1 body + A barcode + TGCA.
- A bottom: reverse-complement A barcode + reverse-complement Read1 body.
- B top: B barcode + reverse-complement historical common body.
- B bottom: historical common body + reverse-complement B barcode + TGCA.

Bodies, complements and historical PE-PCR primers are computed from `illumina`; local `Scene.anneal()` checks both duplexes rather than hand-typing paired columns. Input5′OH and3′TGCA adapter geometry are explicit. The complete genomic precursor and all covalent ligation products remain unassembled. All ordered AA/AB/BA/BB classes persist; no perfect AB selection is asserted.

🟢 FigS9 describes nicks between genomic3′ ends and unphosphorylated adapter5′ ends. Before bisulfite treatment, DNA polymerase I removes adapter nucleotides with5′→3′ exonuclease activity and replaces them by extension from the genomic3′OH, using methylated C replacement nucleotides, proceeding through the adapter end. This is a source-selected repair class, not a prediction of repair efficiency, exact enzyme kinetics or exclusive products. Original unrepaired/partial molecules, excised nucleotides and enzymes remain physical companions until an actual workup. Synthetic adapter methylation does not rewrite native genomic methylation.

🟢 FigS3 establishes actual paired-end fragment acquisition, including overlapping and non-overlapping read classes. Its10-N concatenation is computational; it does not create a physical DNA insert. FigS1 lists historical Illumina PE-PCR primers. The graph keeps bisulfite conversion and PCR descendants separate from original adapter marks; PCR copies are not assumed to retain5mC chemistry. Detailed cleanup, aliquot/QC/pooling, PCR conditions and actual read-cycle count await main Methods, rather than a borrowed GBS recipe.

🟡 The PCR input shows one A-to-B strand from the successfully repaired, converted population. Fig. S1b–c and Fig. S9 support the two methylated adapter bodies that flank the unresolved converted insert. PE-PCR 2 has a 33-base 3′ arm complementary to the B body on this strand. PE-PCR 1 uses the complement of the A body in the opposite orientation. The A1 and B1 values remain inventory examples, and the unknown insert region also covers the genomic-side junction. The PCR product and recovery of other classes remain unresolved.

🟡 The local repair helper preserves source adapter identities/native marks across a conditional selected repair event. It does not simulate complete strand chemistry or conversion probabilities. All new workup boundaries are explicitly unreviewed rather than invented purification procedures.

The standard source tool obtained published SI and result workbooks, but returned no open full defining article. Generator documentation, complete main Methods and run/library originals remain ordinary deferred targets. No absent-sequence, absent-condition or publication-error conclusion is accepted. See the source checklist; neither a capped pass nor independent implementation review supplies the two-reader absence gate.

Independent critical review re-rendered FigS1 from the original at2600pixels, checked all six full ordering/PCR rows and FigS9 chemistry, and approved only the two B-adapter text-match exemptions. Four A/PCR strands remain source-guard checked. This selected transcription/implementation review is not an absence audit.

## Figure S9 ligated and nick-translated contact, 2026-12-04

Published Supplementary Figure S9a–c (p. 11) shows the local PstI-derived overlap on a continuous ligated strand and two separate strands at the nick. The graph now draws this source example at the ligation output, with adjacent genomic 3′-OH and adapter 5′-OH ends, and draws one continuous replacement strand after completed nick translation. The replacement interval follows the same template and carries the source-defined 5-methylcytosines at cytosine positions. These views describe the printed local example within the existing mixture states. Whole genomic sequence, adapter pair assignments, repair extent for individual fragments, workup, and acquisition geometry remain open. No reads were sampled. [Published Supplementary Information](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.3763/MediaObjects/41592_2016_BFnmeth3763_MOESM158_ESM.pdf)


## Elshire predecessor and first PCR contact

Figure S1 attributes the adapter design to [Elshire et al.
2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3087801/). Elshire
Figure 1, Methods and the Discussion describe two unphosphorylated
adapters and ligation of only one strand at each end. The predecessor
uses ApeKI ends, a barcode and a common adapter, and polymerase fill-in
during PCR. epiGBS Figure S1 specifies PstI ends, barcodes on both
adapter types and methylated cytosines. Figure S9 places nick
translation before bisulfite conversion.

The following derived view pairs PE-PCR 2 with the B-side arm of a
selected repaired and converted A-to-B strand. The forward primer
requires a complementary strand. The insert conversion pattern and
actual population of complete amplicons remain open.

```
{{scene: chem.first_pcr_contact()}}
```

## PstI pool preparation and bisulfite recovery

The 2016 author laboratory protocol identifies this paper and describes
pooling aliquots from individual ligations within each species, followed
by QIAquick concentration and an AMPure XP size selection before nick
translation. It directs an aliquot of the nick-translated pool into
bisulfite conversion and purification with the EZ DNA Methylation-Lightning
kit. Its amplification step specifies KAPA HiFi HotStart Uracil+ ReadyMix,
with the Illumina PE-PCR oligos taken from the paper's supplement. The
private graph shows these preparation boundaries. The full defining Online
Methods, kit procedure, and complete post-PCR product geometry remain
open. [Original author laboratory protocol](https://doi.org/10.1038/protex.2016.006)

## Published workbook check and PstI fragment ends

MOESM157 Figure 2a–b gives insert coverage and methylation summaries. MOESM160
gives species-level methylation and differential methylation tables. In MOESM161,
the `Supplementary Fig 1d` sheet includes sequence orders alongside the plotted
barcode statistics. Rows 10–13 corroborate the unbarcoded common-adapter
backbone, both PE-PCR primers and both A1 ordering strands. Rows 13–24 list
12 forward barcode members and their strands. The unbarcoded common adapter
row does not replace the B adapter orders in published Fig. S1a–b, which have
a B-end barcode and are drawn with 5-methylcytosines. The remaining workbook
sheets inspected were result tables. These sources do not assign an A1/B1
pair to a study sample or specify the missing post-PCR workup.

The private graph now shows the two phosphorylated 5′ ends and the opposite
3′ TGCA overhangs of a representative two-cut PstI fragment. This fragment
class uses the reported overhang and canonical PstI cut; the paired genomic
insert is variable. The digest mixture supplies the cohesive ligation. The
adapter 5′-OH boundaries remain nicks until repair. Publication stays
blocked pending the complete defining Methods, relevant kit procedure and
post-PCR workup and run evidence.

### Bisulfite workup before amplification

The companion epiGBS lab protocol names the EZ DNA Methylation-Lightning kit.
The kit instructions place desulfonation after the treated DNA binds to the
column and before the final washes and elution. The private model follows the
eluate into PCR. This workup is inferred from the kit documentation and the
exact study edition remains open. [Companion protocol](https://doi.org/10.1038/protex.2016.006)
[Zymo instruction manual, pp. 4–5](https://digitalassets.avantorsciences.com/adaptivemedia/rendition?clid=SAPDAM&id=fa4576680568fec3729b4f1b54011fe790149c71&prid=original&vid=dc360b467c7a6ceee078c3b662a545cf71eaea87#page=5)

### Reciprocal priming on the copied strand

Figure S1d gives the PCR primer A order and the A adapter body. The
private schematic checks the primer's 3′ suffix against the complement
of the full A arm on a conditional first copy. The native copy extent,
study barcode assignments, and complete products remain open.
[Published article and supplements](https://doi.org/10.1038/nmeth.3763)

The conditional first copy starts with the complete primer B order from
the same Figure S1d workbook. Its new tract starts at the copied B barcode
and continues through the unresolved converted insert to the A adapter,
preserving the barcode identities. The derived A arm receives primer A in
the same view. This molecular example assumes extension reaches the end of
the selected template. [Published article and supplements](https://doi.org/10.1038/nmeth.3763)

## Per-species amplification pool and final library

The original [Wagemaker epiGBS laboratory protocol, steps 15–20](https://www.researchsquare.com/article/nprot-4485/latest.pdf#page=3)
describes four PCR reactions per species, pooling the products, Qubit
and Bioanalyzer checks, and subsequent pooling for paired-end HiSeq 2500
sequencing. Those products and assay results now replace the opaque
post-PCR transition. The optional MiSeq nano-run used to guide
rebalancing is separate from the graph’s final library route.
The exact run cycles, ordered native sequencing primers and predecessor
adapter-generation source remain open.

### Checkpoint 4040 source follow-up

The cited Elshire GBS original prints an unbarcoded common adapter and a distinct barcode adapter in Figure 1a and Choosing REs and Adapter Design. Its fixed common-adapter body agrees with the epiGBS B arm in Supplementary Fig. S1a. The epiGBS local source establishes the B barcode, methylated cytosines and PstI contact. This closes the predecessor design review for that component. Defining published full Methods, native run primers and full covalent products remain open. [Elshire original](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0019379) [epiGBS Supplementary Information](https://doi.org/10.1038/nmeth.3763)

## Combined archive and plant readout

The defining paper links PRJNA287755. Its combined raw R1 and R2 entries
SRR2075387 and SRR2075388 each report a 125-base primary field and
a one-base secondary field, both fixed. The 126-base spot total combines
the two fields. Both entries carry a Daphnia magna sample label and a
combined R1 or R2 library name. The archive confirms HiSeq 2500 and leaves
the extra field’s role, the plant-specific acquisition mask and HiSeq mode
open. The readout shows the original inline identifiers before the
fragment sequence from each end. Supplementary Fig. S1a reports 4–6 bases
for the A barcode and four for B. The open plant route now follows one
PstI-cut fragment through ligation, nick repair, conversion and copying.
The final paired A/B library is an inference from reciprocal priming
on a complete first copy. Its native sequencing primer occupancy and
sample-specific barcodes remain open. Complete pool preparation is
available in a disclosure.
No reads were sampled.
[Defining article](https://www.nature.com/articles/nmeth.3763)
[Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA287755)

## Nucleotide supply for repair of the adapter nick

Published Supplementary Figure 9 distinguishes the DNA polymerase I
reaction from the nucleotides it incorporates. The exonuclease
removes the adapter-side base, and the opposed G templates addition of
5-methyl-dCTP. The new incorporation is distinct from methylation
already present on the ordered adapter. The local view does not fix a
native genomic methylation state or a repair endpoint for every fragment.
[Published article and supplement](https://www.nature.com/articles/nmeth.3763)

The official study RunInfo lists the raw and split paired deposits with
combined-pool names under a single Daphnia sample label. This confirms
the filing of the pool. It leaves the analytical plant sample's direct
instrument-cycle and index assignments open. [Study BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA287755)

## Re-enable attempt (2026-12-20)

The full text and Online Methods of the defining Nature Methods article are still unavailable. The article is not in PMC or Europe PMC, and the publisher route is paywalled from this network. The pending hold therefore stays and the protocol stays disabled.

## Published Online Methods review (2026-12-20)

The user supplied the published article (`user_epigbs_nmeth.3763.pdf`) and the SI
(`user_epigbs_41592_2016_BFnmeth3763_MOESM158_ESM.pdf`, byte-identical to the copy already
reviewed). `tools/scrape_primers.py` was run on the source directory.

- 🟢 Restriction digestion: 400 ng gDNA, 40 µL 1× NEBuffer 3.1 with BSA, 40 U PstI (R0140S),
  37 °C for 17 h.
- 🟢 Adaptor ligation: barcodes differ by ≥3 steps, A barcodes 4–6 bp, B barcodes 4 bp;
  1,200 pg of each adaptor (Supplementary Fig. 1) with 40 µL digest, 1× T4 DNA ligase buffer,
  4,000 U T4 DNA ligase, 60 µL, 3 h at 22 °C then overnight at 4 °C, no inactivation.
- 🟢 Per-species pooling, QIAquick cleanup to 60 µL, 0.8× AMPure XP (>200 bp), 24 µL eluate.
- 🟢 Nick translation (Supplementary Fig. 9): 18 µL library, 2.5 µL 10 mM 5mC dNTP mix
  (Zymo D1030), 1× NEBuffer 2, 7.5 U DNA polymerase I, 25 µL, 15 °C for 1 h.
- 🟢 Optional GBS PCR for QC; bisulfite on 20 µL with EZ DNA Methylation-Lightning
  (98 °C 8 min, 54 °C 1 h, ≤20 h at 4 °C, otherwise per manufacturer).
- 🟢 EpiGBS PCR: four 10-µL reactions per species, 1 µL ssDNA, 5 µL KAPA HiFi HotStart Uracil+
  ReadyMix, 3 pmol of each Illumina PE PCR primer (Supplementary Fig. 1b); 95 °C 3 min,
  18 × (98 °C 10 s, 65 °C 15 s, 72 °C 15 s), 72 °C 5 min; pooling, Qubit, Bioanalyzer
  (150–400 bp, no adaptor dimers); MiSeq nano run for balancing; rapid run-mode paired-end
  HiSeq 2500 with HiSeq v4 reagents (HCS v2.2.38).
- 🔴/🟡 The published Methods repeat the companion protocol's "rapid run-mode … HiSeq v4
  reagents" wording; the published-article claim is added to the existing
  `SourceDiscrepancy('submit_pool')`.
- 🟡 Sequencing primers are the standard PE Read 1 (= TruSeq Read 1) and PE Read 2 primers
  whose sites the printed PE PCR primers install; read cycles are not reported (deposit
  stores 125 bases).

The held item `pending` is discharged; the page uses the shared graph workflow and
readout and carries the completion marker. References 6 (Elshire 2011, inspected earlier)
and 7 (Rigby 1977, nick-translation background) supply no further procedural detail; no
further paper is needed.
