# m6A-REF-seq

Zhang et al., *Single-base mapping of m6A by an antibody-independent method*, Science Advances (2019), [defining article](https://doi.org/10.1126/sciadv.aax0250).

## Sources inspected

🟢 Published original PMC6609220: the manifest identifies open-access publisher content, not an author manuscript. Read Results, recognition and control design (JATS49–69); Methods “RNA materials”, MazF validation, FTO demethylation and “m6A-REF-seq library construction” (139–169); read analysis (171–175); and the separate ligation/qPCR validation context (177–183).

🟢 Published supplementary-material PDF `aax0250_SM.pdf`: printed title/DOI/date and contents; Figure S1–S3/S15 captions; Table S1 data headings and treatment groups; Table S2/S3 headings identifying site-validation probes and qPCR primers. These are not the library kit's adapter table. The scraper ran on the cached article and supplement text. Relevant validation-oligo hits were read in their source context. No rendered image-only sequence table is claimed inspected.

These two originals are the bounded pass. The cached article PDF/XML represent the same original, and the supplemental index is metadata, not an additional independent chemistry original. No superseded-preprint content is used. See [retrieval manifest](ref/MANIFEST.md).

## Boundary relative to MAZTER-seq

🟢 Both independently published methods use MazF sensitivity to the first A in ACA. The represented m6A-REF route explicitly prepares matched FTO-demethylated and minus-FTO-buffer samples before MazF, then uses Vazyme T4PNK and the VAHTS Small RNA kit NR801. MAZTER's inspected no-IP route uses FastAP/PNK, source 3iLL and 5iLL-22 ligations and SuperScript III. Those are different published preparation declarations, not an inferred equality or recipe inheritance. No directed descent between the two methods is asserted from motif or name similarity.

The ChpBK UAC experiments and MazF-K56A experiments are separate validation/screening branches in this article. They are not treated as additional genome-wide sequencing protocols.

## Matched sample prefixes

1. 🟢 Start with source poly(A) RNA: HEK293T total RNA was extracted with TRIzol then purified with Dynabeads, whereas tissue mRNA was purchased. The graph begins at the purified mRNA boundary and keeps these upstream preparations distinct.
2. 🟢 First heat and chill mRNA, before preparing matched FTO-positive and minus-enzyme samples. The FTO reaction uses Fe(II), alpha-ketoglutarate, ascorbate, RNase inhibitor and Tris; incubate at room temperature, then stop with EDTA. The source says the MazF control receives the corresponding reaction mixture without FTO protein. The model records treatment history without declaring complete m6A erasure or assigning residual/intermediate fractions.
3. 🟢 Heat both samples again, chill and digest with MazF. The represented event cuts immediately before ACA; methylated and other uncleaved RNA remains in the reaction population. This is not a complete digest simulator. Source secondary-structure and control filtering further limit interpretation.
4. 🟢 Purify with RNA Clean & Concentrator-5. Treat with source Vazyme T4PNK, then purify again. Exact newly created RNA end chemistry and its mechanistic repair remain unassembled. The graph records these operations without assuming an ATP formulation from another supplier's PNK buffer.
5. 🟢 The source continues with historical VAHTS NR801 small-RNA library preparation, {{= ref_seq.PCR_CYCLES }} PCR cycles, urea-PAGE library purification and HiSeq X10 sequencing. The current molecular prefix ends before that unreviewed kit; an explicit source item keeps its missing model coverage visible. No adapter, reverse transcriptase or PCR primer is supplied from MAZTER or a newer kit.

## Oligos and readout

The main Methods' unmodified RNA-ACA validation substrate is `{{= ref_seq.CONTROL_RNA }}` (RNA, written 5′→3′). The corresponding RNA-m6ACA control replaces the first A of that ACA with m6A. These are validation substrates, not assumed spike-ins or adapters in the NGS preparation. The unmodified control has a source-transcription check. Exact NR801 library oligos/modifications and run-primer landing sites remain unassigned.

🟢 Published analysis explicitly processes paired-end reads and counts internal versus terminal ACA/TGT motifs. Candidate coverage, read-length, RNAfold-structure and FTO-associated change filters are computational. They do not physically remove RNA or change a methylated base into a sequencing mutation. Complete run cycles, index roles/orientation and physical read geometry remain unassigned.

## Deferred questions

- Identify and read the applicable historical NR801 original and construct its physical end, ligation, RT, PCR and run states. An unassigned historical revision is an open question, not an invented inaccessible document.
- Read the directly cited Imanishi et al.2017 MazF methyl-sensitivity original, source reagent documentation and remaining original panels/tables; reconstruct exact cleavage-end/PNK chemistry only where established.
- Further inspect the distinct ChpBK, FTO-validation and ligation/qPCR controls, plus source-linked supporting methods, without merging them into this NGS route.
- An independent source/linked-information pass remains pending. No missing-information claim is confirmed.

## Bounded publication review, 30 October 2026

The published non-manuscript original PMC6609220 Methods139–175 was re-read, especially library-construction167–169 and its separate analysis context. Mandatory bundle oligo scraping was repeated; the printed validation substrates and actual reaction/library paragraph were checked directly. This pass adds one defining original, not a full supplemental or linked-source review. The source-reported 10 ng NR801 input, 15-cycle PCR, 8% urea PAGE and HiSeqX10 remain positive facts; they do not establish the historical kit's complete adapter/RT/PCR/read polymers.

The model keeps matched FTO/MazF and minus-FTO control branches, then stops at purified repaired RNA. Required `historical_nr801` remains unaccounted for. Actual source Qubit analysis, 10 ng kit-input allocation/remaining stock, source-positive DNA-library production, physical gel purification and loading/remainder interfaces remain to be assembled locally with the historical kit/end/read geometry. The current source names NR801 and Vazyme T4PNK; it does not license replacing those declarations with MAZTER-seq, contemporary NR801 or another supplier's PNK recipe.

The applicable historical NR801 documentation identity/revision remains an open target, not an invented unavailable document. The source main and published supplement are available; kit-specific full assembly and linked-source disposition remain unresolved. Validation oligos and the separate dot-blot/ChpBK/K56A/ligation-qPCR experiments do not become sequencing adapters or automatic controls in this selected NGS graph. No missing sequence, reaction detail or read layout is declared confirmed absent.

## Observed cleavage example and library endpoint

🟢 Published Figure 2B identifies the 18S rRNA A1832 site and prints the local reference sequence. The preview uses that observed RNA as a cleavage illustration. The preparation continues to start with purified mRNA, and the 18S window establishes neither the composition of that preparation nor the fragment lengths. The named MazF reagent's v201901Da sheet, note 4, supports the upstream 2′,3′ cyclic phosphate and downstream 5′ OH. Actual post-Vazyme-PNK end states remain unresolved. [Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6609220/), [Takara reagent sheet](https://takara.co.kr/file/manual/pdf/2415A_DS.v1901Da.pdf)

🟢 The source-reported sequence of Qubit sampling, 10 ng kit input, 15-cycle library amplification, 8% urea PAGE cleanup and HiSeq X10 acquisition is now represented with separate retained and excluded fractions where specified. The graph leaves the physical kit reactions unresolved.

The Vazyme-authored NR801 Version 7.1 manual is a candidate original. Sections 5 and 8 describe the RL3 and RL5 strategy, the RT and amplification stages, and a standard 6% PAGE option, while FAQ 1 prints the kit's advertised library structure. Its generic input range and gel specification differ from the study's 10 ng and 8% urea PAGE. The study does not identify a revision or a specific index set, so the manual's generic construction and index sequences remain unassigned to the study. [NR801 Version 7.1](https://www.lifesct.com/download/Manuals/NR801-VAHTS-Small-RNA-Library-Prep.pdf)

## Library input handoff

The Qubit aliquot and the 10 ng kit input retain their respective arm's RNA treatment history and unresolved post-PNK ends. The aliquot and stock allocations do not infer fragment selection or produce new end chemistry. The Results and Figure 1E establish NGS adapter ligation as part of the kit boundary. The study does not specify which adapter end was ligated first. [Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6609220/)

The Data and materials availability statement identifies [GSE125240](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125240) as the study deposit. Sampling is deferred until the procedural source review is complete, including the applicable NR801 original. Introduction reference 29 credits Imanishi et al. for MazF recognition and methyl sensitivity. The selected NGS Methods specify their own MazF treatment and NR801 preparation and do not delegate those procedures to reference 29. The Imanishi full text remains unread in the chemistry review. [Imanishi et al.](https://doi.org/10.1039/c7cc07699a)

The private preview now draws the exact fixed arms and six-position
index window printed in the Version 7.1 FAQ as a separate kit
reference. Its insert width is schematic. The study reports both
paired biological reads, but its exact kit revision, index member,
adapter oligos and sequence applicability remain open.
[NR801 Version 7.1, FAQ 1](https://www.lifesct.com/download/Manuals/NR801-VAHTS-Small-RNA-Library-Prep.pdf#page=8)

Both study arms now show the candidate NR801 reaction order through 3′ adapter ligation, RT-primer addition, 5′ adapter ligation, cDNA synthesis and PCR. The primer is carried into RT from its earlier addition. The study's cycle count and final urea PAGE remain specific to the study. Exact historical kit revision, ordered oligos and occupied sites remain open. [Vazyme NR801 Version 7.1, §§8-1–8-5](https://www.lifesct.com/download/Manuals/NR801-VAHTS-Small-RNA-Library-Prep.pdf)

## Conditional end-healing reference

The Vazyme T4 PNK N102 v21.1 sheet describes ATP-dependent 5′ phosphorylation
and 3′-phosphoryl removal. Its printed 10× buffer contents list Tris, MgCl₂ and
DTT. The mechanistic original by Das and Shuman shows that T4 PNK can open
the RNA 2′,3′ cyclic phosphate and remove the resulting phosphate to expose
3′ OH. The private page now illustrates each possible change on the known
18S reference window, with the downstream 5′ phosphate explicitly conditional
on an available phosphate donor. The study identifies the supplier and
specifies 1× buffer but the historical stock revision and donor supply remain
unresolved. Its native post-PNK states therefore still carry that uncertainty.
[Vazyme N102 v21.1, Introduction and Buffer Contents](https://cellagentech.com/content/product_files/Vazyme/N102_T4_Polynucleotide_Kinase.pdf) ·
[Das and Shuman, Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC3592404/)

The historical NR801 revision, ordered oligos and occupied library sites
remain publication blockers. No public sequencing reads were sampled.

## Candidate RL3 ligation

The Version 7.1 workflow in section 7 marks the 3′ adapter with App, and
section 8-1 identifies that stock as RL3. The conditional reference shows
the 5′-preadenylated RL3 end, the eligible RNA 3′ hydroxyl and the locally
sealed RNA–RL3 junction. The RNA and RL3 sequences remain symbolic in that
view. The study’s 10 ng input and 8% urea gel differ from the manual's
generic conditions. The study revision and actual post-PNK termini remain
unresolved, so the two study arms retain their ligation fallback.
[Vazyme NR801 Version 7.1, §§7–8.1](https://www.lifesct.com/download/Manuals/NR801-VAHTS-Small-RNA-Library-Prep.pdf#page=2)

The private candidate workflow now carries the 3′-adapted RNA through
RT-primer addition into 5′ ligation, then shows both adapter regions on
the selected product. This is the order in NR801 Version 7.1 §§8-1–8-4.
The study-era revision and occupied terminal contacts remain open.

The defining paper’s Methods (RNA library construction, PDF lines 609–616) measures recovered fragmented RNA with the Qubit RNA HS assay before allocating 10 ng to NR801. The two Qubit aliquots terminate as analytical material. The paper’s 15-cycle PCR, 8% urea PAGE in 0.5× TBE, and HiSeq X10 handoff are source-qualified. The NR801 v7.1 manual describes a comparator with different standard input and gel conditions. The study-specific revision and oligos remain open. [Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6609220/). [NR801 version 7.1](https://www.lifesct.com/download/Manuals/NR801-VAHTS-Small-RNA-Library-Prep.pdf).

### The matched HEK293T library pair

The first HEK293T replicate comprises GSM3566973 (MazF, no FTO) and
GSM3566974 (FTO before MazF). The official SRA experiment metadata for
SRR8450805 and SRR8450806 report paired HiSeq X Ten sequencing and two
150-base deposited mates with zero reported length variation. Both private
workflows now extend through the sequencing allocation and show the matched
run. The library adapter contacts, index acquisitions and instrument run
settings remain open. No reads were sampled.
[GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125240) ·
[MazF run](https://www.ncbi.nlm.nih.gov/sra/SRR8450805) ·
[FTO run](https://www.ncbi.nlm.nih.gov/sra/SRR8450806)

### Candidate NR801 read primer geometry

Vazyme's N813–N816 guide v8.1 corroborates the candidate NR801 FAQ
library order and supplies a table of six-base single-index examples.
The private reference uses N813 index 1 as a guide example. Its full
TruSeq Small RNA Read 1, standard TruSeq Read 2 and Index 1 reference
primers all have checked footprints on the guide duplex. The two
payload contacts face the insert and the Index 1 contact faces the
six-base example. The exact study index, loaded primers and kit
revision remain open.
[Vazyme index guide](https://shop.helicon.ru/upload/iblock/3cc/yzz0oickbhevovv2n0o4urzsms0edfh0/N813.pdf) ·
[UC Davis primer reference](https://dnatech.ucdavis.edu/faqs/can-i-use-custom-sequencing-primers)

The candidate NR801 route now shows the Version 7.1 preadenylated RL3
stock at the conditional 3′ ligation step. Both products carry their
inferred RNA–adapter junctions into subsequent reactions. The RT
primer enters before 5′ ligation as a retained reagent with unassigned
occupancy. The historical adapter orders and actual RNA termini remain
unresolved, so the protocol stays disabled.

The 2019 Vazyme overview lists N813–N816 as the index primer product
family for NR801. This establishes that the pairing was available at
the time of publication. The study-selected set, member, kit revision
and occupied contacts remain unresolved.
[Vazyme 2019 RNA-seq overview, Small RNA-Seq](https://www.lubio.ch/assets/PDFs/Vazyme_Library_Prep_for_RNA-Seq_190604.pdf#page=4)

The bounded NR801 v7.1 comparison separately heats and chills RL5 before it joins the previously primed RNA and carries the distinct RT buffer into first-strand synthesis. Sections 8-3 and 8-4 support those preparation steps. The published 8% urea PAGE remains the study route. The comparator’s non-denaturing 6% PAGE does not establish a study kit version or a native adapter order.

The HEK293T replicate 1 records store fixed 150-base mates for both MazF
alone and FTO followed by MazF. The Methods distinguish ACA or its
strand-equivalent TGT at read ends from intact motifs within reads. The
matched FTO comparison and structure screen constrain the candidate call.
Instrument cycles and loaded primer positions remain open.
[Published processing Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6609220/)
[Minus-FTO archive](https://www.ncbi.nlm.nih.gov/sra/SRR8450805)
[Plus-FTO archive](https://www.ncbi.nlm.nih.gov/sra/SRR8450806)

## Library rebuilt under the vendor-chemistry rule, 20 December 2026

The user decision of 20 December 2026 lets standard vendor chemistry be drawn from an authoritative vendor document, marked inferred, with the kit named. The study names the VAHTS Small RNA Library Prep Kit (Vazyme NR801) and changes only the input (10 ng fragmented mRNA), the cycle count and the gel (8% urea PAGE). It does not change the kit chemistry. Two Vazyme originals on disk print the same final library. These are NR801 Version 7.1 FAQ 1 and the N813–N816 index guide Version 8.1 ("structure of libraries"):

`AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGACGATC——Insert——AGATCGGAAGAGCACACGTCTGAACTCCAGTCACIIIIIIATCTCGTATGCCGTCTTCTGCTTG`

🟢 The selftest matches both originals letter for letter. In the map, P5 is followed by the 5′ small-RNA adapter interval `{{= ref_seq.TRUSEQ_SMALL_RNA_RA5 }}`. The insert comes next, then the Read 2 interval `{{= ref_seq.RL3_REGION }}{{= ref_seq.INDEX_SPACER }}`, a six-base index from the N813 table and the P7 complement.

🟡 The model now draws the whole kit route from that map, marked inferred:
- RL3 (App 5′, §7) joins the healed fragment 3′ end; its drawn bases are the first {{= len(ref_seq.RL3_REGION) }} library-map bases after the insert.
- The RT primer pairs with RL3 before RL5 ligation (FAQ 3) and is drawn as the complement of that interval.
- RL5, an RNA adapter (§6 storage note), joins the 5′ phosphate left by T4 PNK. Its bases are the library-map interval before the insert.
- The RT primer copies through the fragment and RL5.
- The N813 universal primer (P5 + RL5 interval) copies the cDNA. The index primer family then copies the universal daughter. Each member is P7 + a six-base index + the TruSeq Read 2 arm, and its 3′ end pairs with the copied RL3 interval.
- The representative insert is the published Figure 2B 18S window `{{= ref_seq.DOWNSTREAM_18S }}`, which begins at the MazF-cut ACA. That ACA is where Read 1 starts (fig. S3).

The vendor documents do not print the exact RL3/RL5/RT/PCR primer orders. RL3's 3′ extent and polymer, and the RL3/index-primer boundary, are not printed either. The orders shown are therefore inferred from the library map. The study does not name its index member, so the index stays a six-base window drawn from the N813 table. The study does not report index-read acquisition or instrument cycles. The deposited HEK293T replicate 1 runs (SRR8450805 and SRR8450806) store paired 150-base reads. The holds `nr801_study_revision` and `native_library_occupancy` are discharged as modelled on this basis. No published discrepancy was found. The manual's 6% PAGE and generic input are protocol options the study replaced; they are not conflicts.
