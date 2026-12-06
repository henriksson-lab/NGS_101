# nano-CUT&Tag — source notes

Defining paper: Bartosovic et al., *Nature Biotechnology* (2023), [doi:10.1038/s41587-022-01535-4](https://doi.org/10.1038/s41587-022-01535-4).

- 🟢 PMC full text, Methods and Supplementary Table 1 were read.
- 🟢 Secondary nanobody–Tn5 fusions bind mouse or rabbit primary antibodies and carry distinct MeA barcode oligos.
- 🟢 Targeted MeA tagmentation is followed by 10x Chromium linear amplification, a second standard-Tn5 tagmentation with MeB/Me-Rev, and PCR.
- 🟢 Supplementary Table 1 prints the exact representative BcdB top oligo as
  S5–`TCCACGC`–`ATAGAGGC`–`GCGATCGAGGACGGC`–ME, plus MeB and
  5′-phosphorylated Tn5_Rev. Only the terminal 19-nt ME duplex is loaded on Tn5.
- 🟢 **Published sequence correction:** The author protocols.io v2 PDF materials
  table, extracted lines 123–138, gives BcdA/B/C as S5–`T`–barcode–connector–ME,
  omitting `CCACGC`. Its correction at lines 271–293 explicitly calls the earlier
  strings wrong and restores S5–`CCACGC`–barcode–connector–ME; published
  Supplementary Table 1 rows 3–14 agrees. The model uses the corrected BcdB
  oligo. 🔴 Whether any earlier experiment used the erroneous strings is unknown.
- 🟢 The Methods state the molecular order: deterministic MeA tagmentation, 10x
  droplet linear amplification and cell barcoding, MeB-only second tagmentation,
  then 10x scATAC PCR.
- 🟢 The published run is 36-8-48-36 (R1-I1-I2-R2), with exact custom R1 and I2
  primers and standard R2/I1.
- 🟢 The page lists the source's full BcdA/B/C × 0N–3N adapter family. The
  public reaction graph draws the representative BcdB_0N/H3K27ac branch; the other
  members differ only in the modality barcode and variable sequencing stagger.
- 🟢 The linked 10x Chromium Next GEM Single Cell ATAC v1.1 guide CG000209 Rev G, Appendix A1 (lines 3729–3829 in the extracted copy), prints the gel-bead P5–N16–partial Read1N oligo and SI-PCR primer scaffolds. The cell barcode and sample index are variable windows. On the inferred end-completed reference, the forward primer binds the P5 end, and the reverse primer binds the 15-base partial Read2N arm while carrying P7 and the sample index as a 5′ tail. The index placeholder does not assign an experimental plate member.
- 🟢 The author protocol's optional-barcode citation to Amini et al. 2014
  (doi:10.1038/ng.3119) leads to its original Supplementary Table 4. Rows 9–11
  print the same P5 adapter scaffold and first three eight-base barcodes as the
  nano-CT BcdA/B/C rows. The workbook's correction notice says its first five
  rows were missing from the initial 2014 online supplement and were restored
  on 20 May 2015. This predecessor supplies optional barcode candidates; the
  nano-CT paper's own table remains the authority for its named BcdA/B/C oligos.
  Two independent readers checked the Amini original and corrected table in
  the source-review checklist.

- 🟢 **Conflicting fusion-deposit numbers:** Published Supplementary Table 4
  lists anti-rabbit-Tn5 as Addgene #183637 and anti-mouse-Tn5 as #183638.
  The original public [#183637 deposit](https://www.addgene.org/183637/) names
  psfaMs-Tn5 and explicitly says anti-mouse;
  [#183638](https://www.addgene.org/183638/) names psfaRb-Tn5 and says anti-rabbit.
  Both cite this paper. The graph retains the named species affinities rather
  than assigning the conflicting deposit IDs to historical samples. Current
  deposit identities do not independently prove the physical reagent used.
- 🟢 The author's linked `debarcode.py` detects the eight-base modality barcode
  immediately before the reverse-complement outer-connector/S5 pattern and
  extracts 16 cell-barcode bases after it. Its barcode choices are detected
  from input reads or supplied by the caller; its default of three candidates
  is not an experimental barcode-to-antibody assignment. The molecular model
  uses BcdB/H3K27ac from the author study configuration as its representative branch.

- 🟢 **Nanobody provenance checked in the original:** Pleiner et al. 2018
  ([doi:10.1083/jcb.201709115](https://doi.org/10.1083/jcb.201709115)),
  Supplementary Table S1, identifies TP1170 as an anti-mouse κ-chain/Fab
  binder and TP897 as an anti-rabbit Fc binder. The table also records
  cross-reactivity, so these names are reported target affinities rather
  than claims of absolute species exclusivity. Nano-CT's own published
  supplement supplies the full fusion sequences. This predecessor is
  antibody provenance; its dye-labeling and expression procedures are not
  transferred into the molecular library construction.
- 🟢 **Optional accessibility branch:** Nano-CT Methods “nano-CT with
  ATAC-seq” cites Corces et al. 2017
  ([doi:10.1038/nmeth.4396](https://doi.org/10.1038/nmeth.4396)). The original
  Omni-ATAC Methods and Supplementary Protocol 1 describe the accessibility
  preparation and transposition front end. Nano-CT explicitly changes the
  loaded adapter to barcoded MeA/Me-Rev and subsequently follows its own
  Chromium/MeB library construction. Omni-ATAC's ordinary Ad1/Ad2 PCR
  continuation therefore does not define the Nano-CT endpoint. The current
  representative graph covers antibody-targeted molecules; the optional
  accessibility branch remains a declared modeling limit.

- 🟢 **Study barcode assignments recovered from the author configuration:**
  The article-linked repository README points to
  [config/config.yaml](https://github.com/mardzix/bcd_nano_CUTnTag/blob/7657a3a9f15e798b0a8d2ba01ab7f3006a238d21/config/config.yaml).
  In its named study samples, BcdA `TATAGCCT` labels ATAC, BcdB `ATAGAGGC`
  labels H3K27ac, and BcdC `CCTATCCT` labels H3K27me3. The linked
  [nanoscope instructions](https://github.com/bartosovic-lab/nanoscope)
  corroborate this mapping. These assignments belong to those configurations;
  barcode sequences do not have inherent antibody affinities. The earlier
  repository drawing used BcdA as a generic antibody-targeted example. It
  now draws BcdB/H3K27ac to agree with the source-defined study branch. This
  was a repository modeling correction, not a publication error.

- 🟢 **Bounded pass 2026-10-17 (round 13), library-preparation steps:**
  Published PMC10264246 Methods “nano-CT”, “Single-cell indexing and library
  prep” and “Sequencing setup” (JATS text lines 189–209) and published
  Supplementary Data Fig. 2 (MOESM1 lines 134–181) were re-read. The graph now
  draws the source-stated post-GEM SILANE/SPRIselect recovery (CG000209 Steps
  3.0–3.2), the Zymo DNA Clean & Concentrator-5 column after the 30 min, 37 °C
  MeB-only tagmentation, 10x Amp Mix SI-PCR for 11–15 cycles, and the 0.4×/1.2×
  two-sided SPRIselect selection before sequencing. First tagmentation is
  10 mM MgCl2, 1 h at 37 °C, stopped with EDTA in DNB/BSA. Supplementary Data
  Fig. 2 draws the same P5–N16–S5–CCACGC–barcode–connector–ME read-1 side,
  custom R1/I2 and 36-8-48-36 layout as the model (it uses BcdA as its example).
- 🟡 **Repository correction:** the earlier graph drew a separate pre-partition
  gap-fill polymerase. The paper does not describe one; it delegates GEM
  incubation to CG000209 Step 2.5, whose program is 72 °C for 5 min then 12
  cycles of 98/59/72 °C. The model now assigns gap filling to that initial
  72 °C GEM hold with the 10x Barcoding Enzyme; that role assignment is our
  reading of the printed program, not a sentence in either source.

### Post-MeB template and final PCR program

The published Methods carry the MeB reaction through Zymo column purification directly to sample-index PCR. The precursor now represents the recovered DNA mixture. The separate primer-binding view uses an inferred end-completed duplex. Native occupancy in the recovered mixture remains unresolved. The exact gap state after MeB transfer and timing of end completion remain unresolved.

The published Methods and the referenced 10x CG000209 Rev F Step 4.1 list an initial 98 °C denaturation. The authors' protocols.io v2 step 53 lists a preceding five-minute 72 °C hold and 13 cycles. The graph follows the published 11–15-cycle route.

[Published Methods](https://doi.org/10.1038/s41587-022-01535-4) · [Authors' detailed protocol v2 and attached 10x guide](https://doi.org/10.17504/protocols.io.8epv59o8dg1b/v2)

### Double-sided library selection

The published Methods specify post-index PCR SPRIselect at 0.4× and 1.2×
and delegate the transfers to CG000209 Rev F Step 4.2. The diagram now
carries the first supernatant into a second bead binding, keeps the wash
and rejected fractions separate, and carries the recovered eluate into
library QC and sequencing. The Qubit and Bioanalyzer contribution has no
assigned aliquot size and does not enter the sequencing library.
