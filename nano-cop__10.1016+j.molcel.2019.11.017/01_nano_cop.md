# nano-COP: direct sequencing of nascent RNA

Drexler et al., *Molecular Cell* (2020), [doi:10.1016/j.molcel.2019.11.017](https://doi.org/10.1016/j.molcel.2019.11.017).

The selected poly(I) preparation follows the original through supportive
reverse transcription, motor-adapter ligation, two RNA cleanups, and direct
sequencing of native RNA. The published STAR Methods confirm this sequence
of operations. Exact occupied geometry and per-sample kit assignments
remain unverified. Poly(A) and no-tailing alternatives remain separate
source-local prefixes.

## Sources and actual reading

- `j.molcel.2019.11.017_PMC7060811.xml.txt` is an accepted author manuscript, explicitly marked unedited at 269, not the publisher version of record. Inspected introduction/results 44–68; 4sU purification 160; native-RNA library methods 176; read processing 180/192; Fig. 1 legend 688; historical kits in key resources 764. The whole available bundle scraper returned zero oligo hits.
- The manifest records four actual gated supplement originals (one PDF and three workbooks). They were not read or declared irrelevant. The main article explicitly locates custom ONT_oligoA/ONT_oligoB_C10 in Table S4 and per-sample kit/tail assignments in Table S1; those remain blocked.

No direct adapter sequence is declared absent because the incomplete source bundle yielded zero hits. No preprint or modern ONT manual is substituted for the historical source.

## Source preparation and preserved physical material

🟢 Cells receive an 8-min 4sU pulse. Cellular fractionation enriches chromatin-associated RNA. RNA undergoes Biotin-HPDP treatment, chloroform/isopropanol recovery, streptavidin capture, source washes, DTT elution and miRNeasy cleanup with DNase treatment. This selects recently transcribed chromatin-associated RNA; the local model does not turn 4sU into U or assign positions/occupancy to the label.

Released/soluble reaction material remains molecular material until a documented extraction, precipitation or wash separates it. The graph marks those physical rejects explicitly. Source rRNA depletion uses Ribo-Zero Gold or RiboMinus v2 depending on sample; Table S1 is gated. Its internals and rejected-material fate remain a marked unresolved operation rather than an invented kit mechanism.

## Native-RNA branches

| Branch | Tail preparation | Ligation recognition |
|---|---|---|
| Poly(A) | NEB E. coli PAP, 37 °C 1 h for unperturbed samples; source also reports Takara PAP, 37 °C 7.5 min for PlaB/DMSO samples | Provided T10 splinted adapter |
| Poly(I) | Yeast PAP with **ITP**, 37 °C 30 min | Custom C10 splinted adapter from Table S4 |
| No added tail | No enzymatic poly(A)/poly(I) addition | Captures an endogenous-tail-compatible subpopulation; no universal ligatable end is assumed |

The default local graph scopes poly(I); `graph_for_tail` also exposes A and no-tail controls. The current A instance represents the specified unperturbed NEB route; the alternative Takara reagent/timing remains a named source instance, not a separate protocol entry.

🟢 Historical SQK-RNA001/RNA002 libraries use T4 DNA ligase for 3′ adapter ligation and SuperScript III RT. The source explicitly says the resulting cDNA is **not sequenced**: it reduces RNA secondary structure. Motor-adapter ligation and cleanup follow. Native RNA travels through the pore from its 3′ end toward its 5′ end; the source runs FLO-MIN106 flowcells for 48 h. No fixed base-cycle count follows from that duration.

The local `NativeRNA` class preserves **inosine** in the artificial tail, distinguishes C10 from T10, and retains RNA as the sequenced polymer after supportive RT. It does not replace the tail with generic DNA/N bases, assign tail length, or assume the complete gated adapter geometry. RNA/I recognition is a source-specific state declaration, not a new global IUPAC complement rule. The exact supporting RT-primer identity remains unreviewed.

## Lineage and readout limits

Explicit conceptual predecessor: Garalde 2018, [doi:10.1038/nmeth.4577](https://doi.org/10.1038/nmeth.4577), adopted for direct RNA sequencing at manuscript Results 52/56 and reference R27. Scope: native-RNA nanopore readout strategy. Historical RNA001/002 components are not equated with modern RNA004 adapters. POINT-nano's cDNA sequencing and nano-COP's native RNA readout remain chemically distinct.

Nascent RNA 3′ ends support transcription-position/splicing analyses, but alignment/basecalling uncertainty, native polyadenylation and splicing intermediates require the source's computational filtering; none is a physical molecular discard in the graph. The present model does not implement those analyses.

The public scope is the source-selected poly(I) native-RNA preparation, not complete chemical reconstruction of every historical kit or sample. Deferred: VOR comparison, gated TablesS1/S4, exact adapter/RT/motor geometry, rRNA-kit mechanics and remaining source review. No accepted missing-disclosure claim.

## Source-positive sequencing preparation (bounded follow-up, 2026-10-30)

🟢 Associated-manuscript Methods176 explicitly purifies the supportive-RT sample with RNACleanXP beads, ligates a sequencing adapter with preloaded motor protein, performs a second RNACleanXP purification, resuspends in ElutionBuffer, mixes with RNA RunningBuffer and loads a primed FLO-MIN106 flowcell for48h using MINKNOW direct-RNA defaults. These operations are now modeled. Native RNA is the sequencing-library substrate; its copresent supportive cDNA is not a substitute DNA endpoint. No fixed base-cycle count is inferred from run duration.

The selected source500ng RNA contribution and final loading contribution retain separately marked untransferred stocks with unassigned presence/amount/fate. SourceHPDP and DTT are molecular contributions; precipitation, columns and washes provide the actual physical rejects. The two named custom adapter oligos and preloaded motor/adapter are components of their aggregate source inventories, not invented additional free-reagent doses. Stock count/packaging remains unassigned unless the original explicitly specifies a preloaded stock.

The partial C10 recognition view places unknown context on both sides: it does not assign a reviewed whole TableS4 oligo, terminal polarity or exact ligation-ready end. Supportive RT remains an opaque source-positive RNA-to-cDNA operation with exact priming/nucleotide relation unassembled, avoiding a guessed fresh primer. Motor attachment likewise does not select an unreported fresh ligase or modern motor identity. RNA001 versus RNA002 and rRNA-kit alternatives remain unresolved sample assignments from unread TableS1; this is not a whole-version-equivalence claim.

A literal reviewed input/step inventory covers the selected Methods160/176 operations only. No SourceItem was deleted or excluded. The existing alternative A/no-tail prefixes retain their earlier limitations. This follow-up uses the same one accepted-manuscript original and mandatory cached-bundle scraper, with no acquisition or source expansion.


## Supportive reverse transcription and motor-adapter ligation

The [published article PDF](https://dhmg.amu.edu.pl/uploads/molcell2022.pdf),
STAR Methods p. e4 (“Oxford Nanopore direct RNA library preparation and
sequencing”), confirms the accepted manuscript's order. SuperScript III
copies the ligated RNA into supportive cDNA. RNAClean XP cleanup supplies the
precursor for ligation of the separate sequencing adapter with its preloaded
motor protein. Another RNAClean XP cleanup follows. The model shows these
as reverse transcription and ligation, with the native RNA and supportive
cDNA distinguished in the handoff. The first adapter stays with the RNA.
The RT-initiating oligo, its landing and copy extent, and the accepting
strand and reactive ends for the motor-adapter ligation remain unverified.

The authors' [2021 protocol extension](https://doi.org/10.1038/s41596-020-00469-y)
provides oligo orders for its SQK-RNA002 C10 preparation in Materials and
Box 4. The selected 2020 poly(I) example still needs Table S4 to establish
which exact custom adapter was used. The later orders are a separate
source-qualified follow-up.


The poly(I) reaction workflow now shows the source-described C10 recognition tract in the adapter preparation and retained complex. The tract is drawn independently from the attached RNA region. The complete oligo, its flanks and the exact occupied junction still depend on Table S4.

## Original Table S4 adapter orders recovered

The [combined published study PDF, page 44](https://dhmg.amu.edu.pl/uploads/molcell2022.pdf#page=44) includes the study’s actual Table S4. It prints `ONT_oligoA` as `/5PHOS/GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC` and the C10 oligo as `GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCCCCCCCCCC`, both written 5′→3′. Table S4 names the latter `ONT_oligoC_C10`. STAR Methods p. e4 instead names `ONT_oligoB_C10` and points to that table. The model uses the printed C10 sequence and records the name difference.

The two DNA oligos pair over a 20-base stem. The C10 tract extends beside oligo A’s phosphorylated 5′ end. The [historical RNA002 sequence-specific RTA design](https://nanoporetech.com/resources/research-area/human-genomics/document/ss-direct-rna-sequencing-sqk-rna002) corroborates the adapter architecture. The inferred local model joins the RNA 3′ end to oligo A’s 5′ phosphate. The terminal ten-inosine window represents the selected register, with the actual occupied register and total tail length unassigned. The model checks the DNA–DNA stem separately from the reported inosine recognition. Supportive cDNA, its priming connectivity, and the motor-adapter reactive ends remain separate source questions. The dedicated Table S1 workbook was not inspected and no raw reads were sampled.

The cited Garalde predecessor shows the preloaded sequencing adapter attaching
to an overhang of the first adapter in its yeast library (Fig. 1A and Online
Methods, “Library preparation and sequencing”). This locates the attachment
in the predecessor design. The selected nano-COP poly(I) library uses a
custom first adapter and the defining STAR Methods name two kit generations.
The study-specific kit assignment, the accepting strand and the motor
adapter's end chemistry still require the historical kit originals and
Table S1. [Garalde et al., published article](https://cmb.i-learn.unito.it/pluginfile.php/13256/mod_folder/content/0/Biblio_Nanopore_NatMethods2018.pdf)

🔴 The motor-bearing adapter is the kit's RNA Adapter (RMX). STAR Methods name it only as the sequencing adapter with preloaded motor protein, and Table S4 prints only the two custom C10-adapter oligos. RMX strand sequences and its ligating end are proprietary ONT kit components. No study, ONT protocol or standard vendor sequence was identified for them, so the page keeps a labelled placeholder (2026-12-20 unresolved-primer pass). This is not an accepted missing-disclosure claim.

### Column treatment and direct RNA acquisition

The RNA purification Methods specify DNase I treatment on the
miRNeasy column after DTT release. The graph follows the retained
column material into DNA digestion and then recovers the RNA fraction.
The direct RNA endpoint records one variable-length RNA read. Kit
assignment and the native read-start chemistry remain open.
[Study Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7060811/)

## Physical rRNA depletion

The nano-COP Methods name Ribo-Zero Gold MRZG126 and RiboMinus v2
A15020. The published manufacturer guides for those catalogue numbers
both hybridize rRNA probes before magnetic capture and recover the
RNA-enriched supernatant. The graph follows that shared sequence and
excludes the bead-bound fraction. The sample-specific kit choice,
probe orders, extent of depletion and post-capture concentration
procedure remain open.
[Study Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7060811/)
[Illumina Ribo-Zero guide v02](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/ribosomal-depletion/ribo-zero/ribo-zero-reference-guide-15066012-02.pdf)
[Thermo Fisher RiboMinus guide Rev. 4.0](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0007159.pdf)

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 Oligo A 3′ overhang relabelled as the RMX ligation contact and the C10 oligo 5′ tail as the probable tether site (class d); the RMX role states that ONT publishes no RMX strand.

🔴 Still not published by ONT (class e): the RNA sequencing adapter strands (RMX for RNA001/002; RLA beyond the basecalled stretch for RNA004), the motor and the ligation register. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
