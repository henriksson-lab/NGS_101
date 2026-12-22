# MethylRAD: standard FspEI preparation

Wang et al. (2015), **MethylRAD: a simple and scalable method for genome-wide DNA methylation profiling using methylation-dependent restriction enzymes**, [Open Biology 5, 150130](https://doi.org/10.1098/rsob.150130).

## Inspected originals and scope

🟢 The published article is available as the PMC4680569 JATS XML and printed PDF. Inspected overview §2.1, Figure 1 and its printed caption (PDF p3), Methods §§5.1–5.3 (XML text lines368–382), and the introduction's explicit 2b-RAD development link (line60). The published supplement `rsob150130supp1.pdf` was read at Table S5, **rendered PDF p6**, alongside its extracted text. These are two chemistry originals; the article's XML/PDF are representations of one work.

The mandatory whole-bundle scraper also reports result-tag sequences from the separate results workbooks. Those are pointers, not adopted oligos or another library-preparation recipe. The remaining original identity is counted conservatively as an incidental scraper-only workbook encounter; neither results workbook was inspected as chemistry authority. All investigations closed before implementation. No confirmed missing-information claim is made.

The selected graph starts with prepared Arabidopsis Col-0 aerial-tissue CTAB-extracted genomic DNA and represents the **standard NNNN adapter branch**. It does not reconstruct CTAB extraction, introduce a glucosyltransferase step, or merge the selective RTR branch. Other Mrr-family enzymes named in the paper, such as LpnPI, are alternatives within this method, not extra protocol counts.

## Whole source orderings

🟢 Table S5 prints all oligos 5′→3′. The independent whole-ordering fixtures are retained in `tools/chem.py`; canonical parts are imported and the actual source adapter pairing is computed locally. `AminoC6` is a physical **3′ amine block**, not a nucleotide. No 5′ phosphate is silently added. `XXXXXX` denotes six sample-index positions; Wang et al. do not list the per-sample index bases (Table S5 and Methods §5.2 print only XXXXXX; data in SRA SRP046208, SRP059569, SRP059524). All adapter and primer bodies are printed, so no primer or adapter bases are left as placeholders. The remaining variable positions are biological (locus-specific tag and overhang bases, matched by the degenerate NNNN adapter windows) or the unprinted sample index.

| Oligo | Verbatim ordering envelope |
|---|---|
| Standard/RTR Adap-1 sense | `ACACTCTTTCCCTACACGACGCTCTTCCGATCT` |
| Standard/RTR Adap-2 sense | `GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT` |
| Standard antisense, both adapters | `NNNNAGATCGGAAGAGC(AminoC6)` |
| RTR Adap-1 antisense | `TNNNAGATCGGAAGAGC(AminoC6)` |
| RTR Adap-2 antisense | `CNNNAGATCGGAAGAGC(AminoC6)` |
| P1 | `ACACTCTTTCCCTACACGACGCT` |
| P2 | `GTGACTGGAGTTCAGACGTGTGCT` |
| P3 | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCT` |
| Index primer | `CAAGCAGAAGACGGCATACGAGATXXXXXXGTGACTGGAGTTCAGACGTGT` |

🟡 Antiparallel terminal pairing of the source-written strands is computed with `Scene.anneal`. The terminal NNNN is a degenerate cohesive synthesis pattern, **not a UMI**. Pairing establishes that declared molecular relation; it does not establish the preferred fold, annealing conditions, complete ligation product or end phosphorylation. The RTR TNNN/CNNN source classes are preserved as ordering fixtures but do not enter the selected standard-library graph.

## Source preparation and physical fates

1. Select genomic DNA within the source's 1–200 ng input range. Digest with 4 U FspEI in 15 µl for 4 h at 37°C. The article describes methylation-dependent N12/N16 cleavage and eligible short tags from symmetrically modified sites. Complete genomic cut products, site occupancy, historical activator/buffer allocation and recovery are unassembled. Modified-cytosine enrichment does not independently distinguish 5mC from 5hmC.
2. Remove **5 µl for the 1% agarose digestion QC**; the remaining digest supplies production. Add the source's actual 10 µl ligation master containing the two adapters, ATP and T4 DNA ligase. Its printed 0.2 µM-per-adapter/1 mM ATP/800 U ligase values are retained without deciding whether concentration wording refers to master or final mixture. Adapter, ATP and ligase nodes are components of this same actual addition, not extra doses. Incubate 6–12 h at 4°C.
3. Select **7 µl of ligated material** for a 20 µl P1/P2 PCR with separately named Phusion polymerase, dNTPs and HF buffer. The source specifies 16–22 cycles of 98°C 5 s/60°C 20 s/72°C 10 s and a final 72°C 5 min. Keep untransferred ligation stock separate.
4. Load an unassigned portion of PCR product on 8% PAGE, excise the approximately 100 bp band and diffuse DNA in nuclease-free water for 6–12 h at 4°C. Unloaded PCR stock, gel/workup fractions and retained DNA are distinct. A gel-selected fraction is not assumed perfectly pure.
5. Select **25 ng of recovered DNA** for a separate 20 µl P3/index-primer PCR, with the source's separately named Phusion/dNTP/HF-buffer supplies and 5–7 cycles using the same profile. Purify with QIAquick. The graph retains unused gel-recovered and indexed-library stocks.
6. Figure 1 states physical pooling after sample indexing. Separate sample contributions, the prepared pool, a loading aliquot and the untransferred pooled stock. Methods specify **HiSeq2000 single-end 36 nt**. The six index positions do not establish an acquisition-cycle mask or orientation; those are not inferred from the platform name.

The model does not generate a complete genomic library from matching Illumina handles. Primer envelopes, ordering modifications and adapter-end geometry can be known while whole ligation/PCR products and actual read landing remain unassembled.

## Published overhang discrepancy

🟢 The published overview §2.1 (XML70) says **four-base 5′ overhangs**. The published Figure 1 caption (XML74 and printed PDF p3) instead says **four-base 3′ overhangs**. Both originals' values remain explicit here and in a graph `SourceDiscrepancy` annotation. Table S5 places the NNNN at the antisense **5′ end**, and the computed adapter scene retains that ordering and its terminal paired core. This supports the declared adapter relation; the graph leaves whole enzymatic products and junction chemistry unresolved. It does not silently correct the published caption or claim an independently verified complete digest simulation.

The article explicitly describes a 2b-RAD-inspired method-development route. That documented relationship does not authorize importing the predecessor's SOLiD adapters, enzyme conditions, molecular products or readout.

## Limits of validation

Whole-ordering fixtures cover all nine unique source envelopes, including the unselected RTR alternatives. The external-input source guard covers the four PCR primer envelopes; the adapter molecules produced from the actual master are **outside that guard's external-input scope**, and retain local whole-ordering fixtures instead. A match to the index envelope does not assign its X positions.

The partial graph records source-supported preparation, actual stocks/aliquots and narrow adapter pairing. Its public preparation page retains these open model questions: genomic end distributions, complete occupied substrates/products, historical reagent formulations, ligase end chemistry, exact index assignment/acquisition and full primer landing. The normal source-inventory contract is satisfied for the independently inspected selected preparation; this does not establish complete molecular validation. No source absence, complete reaction validation or full source-review claim is accepted.

## Public preparation scope

The published main overview/Figure1 and Methods5.1–5.3, plus the original rendered TableS5p6, were reread for publication wiring. The existing positive `main`/`s5` source items remain and are mapped to the corresponding digestion/adapter components. A literal independently reviewed operational inventory covers the selected preparation. The5µl digest aliquot is typed as analytical QC; it never enters production again. Whole genomic molecules, exact end chemistry, index assignments and primer/read geometry remain unresolved on the public page. No precursor recipe, current vendor formulation, or confirmed missing-information claim is introduced.

## Primer-defined reference and visible preparation — 17 November 2026

Re-read published main overview2.1/Fig1 (XML70–74), Methods5.1–5.3
(XML368–382), and the actual published TableS5 original PDFp6. Mandatory bundle
scraping was rerun: concatenated sense/antisense hits are not whole single oligos;
the printed rows, six black-highlighted index positions and3′AminoC6 legend were
checked directly. Two originals, no linked predecessor or vendor recipe adopted.

The public page now connects extracted DNA, FspEI-selected tag classes, source
adapter components, cohesive ligation, P1/P2 amplification, PAGE recovery, P3/index
PCR and sequencing. It explains each primer's3′binding portion and which5′arm is
added. A **conditional two-different-adapter reference**, using the source’s32-nt
symmetrically methylated tag class, computes both primer footprints and later copied
ends. Genomic tag bases and the selected sample index stay variable. The reference
does not establish occupied restriction products, universal fragment length, adapter
phosphorylation, an immediately sealed duplex or all ligation-orientation classes.
It does not replace the partial physical preparation graph with a fabricated sample.

Both rounds derive from the source-written primers. The first reference retains
the full Read1/Read2 adapter handles. P3 and the index primer extend these to
P5 and P7/sample-index arms; the index's six Xs remain a source-selected sample
identifier rather than a UMI. Both adapter ends, the preserved genomic class and
index feature survive reference assembly. The source’s5′/3′overhang wording conflict
remains visible; the reference is not evidence that silently resolves it. Loaded
run-primer/index-acquisition geometry remains unassigned, even though the source
reports single-end36 acquisition. No full chemistry or missing-information audit
is claimed by this presentation follow-up.

Both PCRs now use typed reactions with checked contacts on the selected, differently adapted tag class. The P1/P2 representative product is carried through gel recovery and the actual aliquot into P3/index PCR. The genomic cut and occupied ligation junctions, the particular tag, and the sample-index member remain unresolved.

## FspEI cleavage geometry

Wang et al. §2.1 describes N12/N16 cleavage and four-base 5′
overhangs. Figure 1 prints 3′ overhangs. The NEB R0662 product
specification confirms 5′ geometry for the named enzyme. The digest
now shows the selected fully methylated CCGG class with opposing
four-base 5′ ends and a paired interior. Its footprint spans 32
reference positions across both strands. The overhang sequences,
actual genomic occupancy, and other products remain unassigned.
The 5′/3′ discrepancy remains visible on the schematic.
[NEB FspEI product specification](https://www.neb.com/en-us/products/r0662-fspei)

The preparation uses the article's conditions. The current supplier
document supports cut geometry and does not establish historical buffer
or activator allocations, adapter seals or product fractions.

## Scope of the cited tag-generation methods

The original 2b-RAD Figure 1A describes uniform restriction tags from
BsaXI, compatible three-base adapter overhangs and PCR-added sample
barcodes. This establishes the design precedent. MethylRAD’s FspEI
enzyme and four-base adapter window come from its own published methods
and supplement. [Original 2b-RAD paper](https://webdoc.agsci.colostate.edu/mckaylab/publications/wang_etal_2012.pdf#page=2)

Cohen-Karni et al., Figures 3–4 and Table 1, characterize FspEI among
modification-dependent enzymes cutting at offset positions. Their
activator experiments establish context-dependent recognition effects.
The standard MethylRAD workflow retains the reagent inventory printed
in its own Methods. [Cited enzyme characterization](https://pmc.ncbi.nlm.nih.gov/articles/PMC3131316/)

### Post-index PCR recovery

Wang et al. §5.2 (published JATS line 376) names the QIAquick PCR
Purification Kit for cleaning up indexed PCR products before sequencing.
The April 2015 QIAGEN handbook, pp. 18–21, describes both microcentrifuge
and vacuum routes. Both use Buffer PB to bind DNA to the membrane,
Buffer PE to wash it, and elution to recover the purified product.
The graph follows these shared stages, separating the load flow-through
and wash liquid from the DNA that continues to pooling. The study does
not identify the hardware route, eluent choice, or recovery.
[QIAGEN QIAquick Spin Handbook, April 2015](https://c14750.wpmucdn.com/1814/files/2018/06/Manual-QIAquick-PCR-Purification-Kit-Handbook.pdf#page=18)
