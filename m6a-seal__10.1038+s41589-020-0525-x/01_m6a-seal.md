# m6A-SEAL — limited published-source preparation notes

Wang Y, Xiao Y, Dong S, Yu Q, Jia G. *Antibody-free enzyme-assisted chemical approach for detection of N6-methyladenosine*. Nature Chemical Biology 16, 896–903 (2020). [Published article](https://doi.org/10.1038/s41589-020-0525-x).

## Source scope

The published version of record (user download 2026-12-22) and its Methods are now read; see **Published Methods and the modelled library (2026-12-22)** at the end, which supersedes earlier statements here that the full Methods were inaccessible and that the page follows the directional kit.

## Distinct preparation and positive findings

🟢 Supplement Figure1 caption (lines388–391) describes sequential m6A→hm6A→dm6A conversion, followed by MTSEA attachment to the free sulfhydryl group to install a tag such as biotin. This is an enzyme-assisted chemical-labeling strategy, distinct from antibody capture or direct editing methods. It does not establish complete conversion or absolute specificity.

🟢 Figure7 caption (417–420) uses 0.5nmol FTO with 1nmol model RNA, pH7, 37°C, 5min and reports 60% hm6A formation. Figure8 (422–431) screens DTT conditions on model RNA: 200mM DTT, with pH4/3h as selected fixed conditions during the individual optimization axes. These are model-RNA experiments, not automatically the final biological-library recipe.

🟢 Figure9 (433–437) varies FTO concentration for 300ng human poly(A)+ RNA in 300µl, 5min at37°C. Figure15 (461–466) varies oxidation time using 0.2µM FTO on HEK293T poly(A)+ RNA at37°C. Do not combine these experimental scales into one inferred final reaction.

🟢 Figure12 (446–450) reports LC–MS/MS after MTSEA-biotin labeling. Figure13 (452–455) describes removal of endogenous hm6A following95°C RNA fragmentation. Figure17 (471–474) compares 5µg fragmented poly(A)+ RNA and500ng input experiments. These selected captions do not specify the complete capture/elution/library operations.

🟢 Supplement Note3 (583–617) describes independently synthesized spike-in RNAs: HiScribe T7 High Yield RNA Synthesis Kit, 500ng DNA template, 1µl T7 RNA Polymerase Mix in20µl, 37°C16h, phenol/chloroform purification; 300pg modified or unmodified spike-in is added to3µg fragmented sample before library preparation. This is a source experiment's control preparation and allocation, not a claim that every human/rice arm used that same input mass. The literal subsection calls one template “single m6A” and separately labels a capped reagent; exact transcription starts/cap installation are not modeled from prose alone.

## Human input-control library handoff

🟢 The authors’ [HEK293T input-control record GSM4487615](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4487615) names the RNA library kit and separates the two RNA inputs. After fragmentation, an aliquot of the human poly(A)+ RNA is reserved for the input-control library. The enrichment arm instead follows the chemical labeling, streptavidin capture and DTT elution route. The record reports NEBNext Ultra II Directional RNA Library Prep Kit for Illumina for both the reserved input and recovered RNA. The two RNA pools enter library preparation separately. This establishes the RNA-to-kit handoff at the level of the submitter’s sample metadata.

The exact kit revision, any additional fragmentation during library preparation, ligated adapter and amplification primer sites remain open. The published full Methods and matching historical manufacturer protocol are needed before extending this handoff. No reads were sampled.

## Oligo roles and sequencing

🟢 Supplement Table2 (156 onward) identifies qPCR enrichment primers. Table3 SELECT up/down oligos include source5phos annotations and target/control sites. These analytical primers are not assigned as sequencing-library RT/PCR adapters. Note3 supplies spike-in DNA template sequences, specified NTP pools and cap notation, with an underlined T7 promoter in the original. Their full molecules, promoter boundary and modification distributions remain unassembled; no guessed adapter sequence is adopted.

🟢 Table1 (43–44,120) names human HEK293T PE150 on HiSeq-Xten and rice SR75 on NextSeq500. Read cycles are supported by this table; index cycles, index ordering, exact sequencing primers and whole-library strand geometry remain unassigned. Human/rice applications and optimization variants are one method here.

## Deferred work

The publisher-hosted full article remains an outstanding access route, requested in geturl.txt. A publisher-formatted copy now supplies the Methods kit wording below. Resolve the operational biological-sample FTO/DTT/MTSEA recipe, physical capture/elution, the sample record’s kit identification against the published Methods, kit version, oligo roles, stages, side products and full read geometry. Note3 directly identifies HiScribe and EpiMark N6-Methyladenosine Enrichment Kit originals for the control reagents; these are ordinary unreviewed linked sources, not established access failures. Remaining supplement originals have not been read. No missing-information claim is accepted, and related method comparisons do not establish ancestry.

## Private human input and enrichment workflows

The schematic follows the published HEK293T-compatible route. The
published Methods, “Affinity enrichment of biotin-labeled RNA and sequencing,”
reserve biotin-labeled RNA before affinity capture. The deposited replicate-1
input record describes reserving fragmented RNA before labeling. The actual
collection point for the deposited input remains unresolved. The published
Methods call for two DTT eluates collected from the same bead preparation,
then combined and recovered by ethanol precipitation. The schematic preserves
both eluates and does not assign recovery or labeling efficiency.
[Published article copy](https://www.scribd.com/document/901009473/Antibody-free-Enzyme-Assisted-Chemical-Approach-for-Detection-of-N6-Methyladenosine) ·
[Deposited replicate-1 input](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4487614)

The deposited sample names the Ultra II Directional RNA kit. The available
E7760/E7765 revision 4.0, §§4.2–4.4, supports first-strand synthesis and a
dUTP-containing second strand at kit-family scope. The model records
the reported human paired-end acquisition. The exact study kit revision,
any additional fragmentation, the final adapter and PCR assembly, and
physical index and primer sites remain open. No reads were sampled.
[NEB Ultra II Directional RNA kit](https://www.neb.com/en-us/products/e7760-nebnext-ultra-ii-directional-rna-library-prep-kit-for-illumina)

### Directional kit finishing

The NEB purified-mRNA protocol for E7760/E7765 specifies end
preparation, adapter ligation, cleanup, index PCR and recovery.
Both human preparations now show these stages at kit-family scope.
The actual oligo kit revision, any adapter-specific USER treatment,
native junctions, and primer and index assignments remain open.
[NEB purified-mRNA protocol, §§4.5–4.9](https://www.neb.com/protocols/protocol-for-use-with-purified-mrna-or-rrna-depleted-rna-and-nebnext-ultra-ii-directional-rna-library-prep-kit-for-illumina-neb-e7760-e7765)

### Adapter opening in the kit reference

The April 2021 E7760/E7765 purified-mRNA guide treats ligated reference adapters with USER before purification. Both conditional library routes now show that ordering and carry the opened reference precursor into bead recovery. The study's actual adapter stock and USER use remain open. [NEB purified-mRNA reference, §§4.6.5–4.7](https://www.neb.com/protocols/protocol-for-use-with-purified-mrna-or-rrna-depleted-rna-and-nebnext-ultra-ii-directional-rna-library-prep-kit-for-illumina-neb-e7760-e7765).

## Candidate index primer contact

The NEB E7335 Set 1 primer table prints the order for Index 1 with a terminal phosphorothioate bond. Its 30-base contiguous match to the reference opened RNA-library adapter is shown in a conditional PCR detail for both branches. The terminal bond and index are properties of the vendor reference oligo. The historical adapter, index member and full Methods remain unverified.
[NEB adaptor and oligo manual, Set 1 table](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335_e7500_-e7710_e7730.pdf#page=5)

### Published kit designation

The published Methods subsection “m6A-SEAL-seq and library construction” names NEBNext Ultra II RNA Library Prep Kit for Illumina. The HEK293T GEO metadata adds “Directional.” The period-relevant NEB E7770/E7775 manual v3.1 (May 2020) prints the paper’s nonspecific catalog-family name, and NEB distinguishes that family from E7760/E7765. The diagram retains the depositor-specific directional route as a conditional reference while the actual kit, second-strand marking and study adapter remain unassigned. The published human acquisition is HiSeq X Ten paired-end 150 bp. [Publisher-formatted article copy](https://www.scribd.com/document/901009473/Antibody-free-Enzyme-Assisted-Chemical-Approach-for-Detection-of-N6-Methyladenosine), [NEB E7770/E7775 manual](https://www.neb.com/-/media/nebus/files/manuals/manuale7770.pdf), [HEK293T GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4487615).


## Selected readout evidence

The first HEK293T input and enriched samples, GSM4487614 and GSM4487610, link to paired HiSeq X Ten runs SRR11581703 and SRR11581699. Both report 300 bases per spot on average. Their spot counts agree with the corresponding human replicate 1 input and IP entries in Supplementary Table 1, which separately reports paired 150-base acquisition. The archive does not resolve the input collection point described differently in the article and in GEO. No reads were sampled. [Study GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129979) [Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE129979)

The April 2021 NEB guide places bead recovery of the second-strand cDNA before
end preparation. The conditional input and IP library routes now follow that
handoff. The guide postdates publication and describes the directional kit.
The article and deposit differ in kit naming and when input RNA was reserved.
[NEB E7760/E7765 revision 4.0, §4](https://www.uth.edu/cgc/documents/manualE7760_E7765.pdf)

## Published Methods and the modelled library (2026-12-22)

Sources read this round: the published article PDF (`user_ye_s41589-020-0525-x.pdf`), Methods sections **Expression and purification of recombinant human FTO protein**, **Human cell culture and isolation of poly(A)+ RNA**, **FTO oxidation of m6A to hm6A in poly(A)+ RNA**, **DTT labeling of hm6A-modified RNA**, **Biotinylation of DTT-labeled RNA**, **m6A-SEAL-seq and library construction** and **Data preprocessing** (text lines 1410–1600). The user copies of MOESM1, MOESM3 and MOESM4 are byte-identical to the publisher supplements already read.

🟢 Published route: HEK293T poly(A)+ RNA (TRIzol, oligo(dT)25 Dynabeads) is fragmented with the NEB magnesium module. FTO (human aa 31–505, 0.2 µM) oxidizes m6A to hm6A in Fe(II)/L-ascorbate/α-KG/HEPES pH 7.0 at 37 °C for 5 min. 200 mM DTT in HEPES pH 4.0 at 37 °C for 3 h converts hm6A to the thiol-bearing dm6A. MTSEA-XX-biotin (100 µM, HEPES pH 7.0, EDTA, 20% DMF, 25 °C, 1 h) tags the thiol. 50 ng labeled RNA is saved as input; the rest is captured on MyOne Streptavidin C1 beads, washed in high-salt buffer and released by two 100 mM DTT elutions (37 °C 15 min, 50 °C 5 min), combined and ethanol-precipitated. Libraries use the **NEBNext Ultra II RNA Library Prep Kit for Illumina**; human libraries are sequenced on HiSeq X Ten PE150.

🔴→ declared: **Kit name.** The article names the non-directional Ultra II RNA kit; the authors' GEO records name the Ultra II Directional kit. **Input timing.** The article reserves labeled RNA as input; the GEO input record reserves fragmented RNA before labeling. Both are published-versus-deposited conflicts, not errors in the article. The model follows the published article (published version first) and shows both conflicts on the page as source discrepancies. Strandedness of the deposited libraries is left open.

🟡 Standard vendor chemistry (2026-12-20 rule): kit random-primed first strand, dNTP second strand, Ultra II End Prep, NEBNext loop adaptor with dU, USER opening, NEBNext Universal and Index PCR primers and TruSeq read sites are drawn inferred from the NEB E7770 manual and E7335 component orders. The index member is not reported, so the i7 window is a placeholder and the index read is unassigned. Any extra kit fragmentation of the already fragmented RNA is not stated and not modelled.

The page now shows the enriched HEK293T replicate-1 library (GSM4487610) from poly(A) RNA through FTO/DTT/biotin labeling, streptavidin capture, DTT release and the NEBNext library steps to the paired-end readout, with the matched input library as a closed view.
