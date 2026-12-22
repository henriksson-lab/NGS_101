# SHERRY — source notes

Defining paper: Di et al., *PNAS* 2020, [doi:10.1073/pnas.1919800117](https://doi.org/10.1073/pnas.1919800117).

## Sources read

- 🟢 PMC7022195 full-text XML, especially Results and Methods “SHERRY Library Preparation and Sequencing”.
- 🟢 PNAS supplementary methods, pp. 2–4, including the transposome oligos and hybrid-tagmentation conditions.

## Matched bulk-library readout

The project's GSA metadata identifies CRX071830 (F2, SAMC113590) as the 200-ng purified HEK293T RNA SHERRY preparation. The Experiment sheet lists paired-end sequencing on NextSeq 500, with 75 bases per mate in the metadata. Its three run records, CRR084363–CRR084365, each list separate mate files. These entries describe the experiment. Read files were not sampled and the index acquisition remains open. The HiSeq 4000 ligation and strand tests are separate from this selected bulk run. [GSA project](https://ngdc.cncb.ac.cn/gsa/browse/CRA002081) · [Experiment CRX071830](https://ngdc.cncb.ac.cn/gsa/browse/CRA002081/CRX071830)

Figure S2 shows eight bases for each physical index, with Index 1 at P7 and Index 2 at P5. In this example the cDNA retains adaptor A and copies adaptor B. The canonical P5/P7 bases in the diagram are inferred reference arms. The precise bulk primer orders, index members and occupied PCR sites remain open. The supplementary steps explicitly name TD202 for the single-cell route. For the selected bulk route they specify indexed common primers. No public sequence reads were sampled.

The CRA002081 metadata was retrieved with the public `file/exportExcelFile` POST (type=3, dlAcession=CRA002081) and cross-checked against the `search/getRunInfoByCra` export (searchTerm=CRA002081, totalDatas=9999, downLoadCount=9999). The standard browser-facing project page presented a verification screen to command-line retrieval. The public exports supplied the experiment and file records.

## Construct-changing steps

- 🟢 Poly(A) RNA is copied with poly(T)30VN and SuperScript II; the ISPCR tail and TSO used by Smart-seq2 are omitted.
- 🟢 Tn5 is loaded with `CTGTCTCTTATACACATCT` plus either `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG` or `GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG` and directly tagments the RNA/cDNA hybrid.
- 🟢 These are the unmodified standard SHERRY adaptor sequences printed in the
  supplementary methods. The supplementary Fig. S4 experiments separately make
  `rCrArG` or terminal `rG` substitutions at the 3′ adaptor ends; those experimental
  variants are not silently applied to the standard library construct.
- 🟢 Extension uses SuperScript II for 10/200-ng input or Bst 2.0 WarmStart for 100-pg input, followed by indexed common-primer PCR.
- 🟢 The paper's strand tests show that tagmented cDNA contributes most of the final library, although adapter transfer to both RNA and DNA was demonstrated.
- 🟡 The source-limited final construct identifies a heterologous S5/S7 amplifiable endpoint. Its bulk primer orders, PCR contacts and exact native gap-fill topology remain unassigned; candidate non-amplified outcomes are not automatically physical discard fractions.

The paper sequenced on NextSeq 500 or HiSeq 4000. No UMI or cellular-barcode region is assigned in the current standard SHERRY model; this is not a publication-wide absence finding.

## Bounded curation round 4 (2026-10-16)

Inspected: Published PMC7022195 JATS175–180, Library preparation and sequencing.

Specified input-dependent gap-extension mixture (SuperScript II/Q5 versus Bst2.0 WarmStart) and 12/15/25 PCR cycles for 200ng/10ng/100pg RNA. Candidate non-amplifiable Tn5 products remain unresolved rather than presumed physically discarded.

Deferred: Published supplementary oligos, transfer strand geometry and actual gap-fill products; final 1:1 bead cleanup and read acquisition. This pass does not establish a complete source review or publication-wide absence.

## Native graph migration, batch 5 (2026-10-18)

Inspected: Published PMC7022195 JATS Methods165–181; original PNAS SI pnas.1919800117.sapp.pdf pp.2–4, hybrid formation, transposome assembly and library preparation (text84–169).

Selected the 200-ng purified-RNA branch, 42°C/1.5h RT without ISPCR/TSO, 0.05µl loaded transposome at55°C/30min, SuperScript II/Q5 gap extension at42°C/15min then70°C/15min, 12-cycle PCR and1:1 VAHTS purification. Replaced generic Nextera index-length/arm defaults by local endpoint roles. RNA/cDNA and residual RNA are independent populations; PCR uses the actual gap-extension mixture, with native geometry unresolved. Standard unmodified transfer oligos remain distinct from SI ribonucleotide test variants and scSHERRY.

Deferred: Exact TD202 index-primer members, acquired read/index cycles and complete native gap-fill topology; Picelli2014 transposome and Smart-seq2 predecessor scope remain deferred; no linked-source closure accepted. This capped pass is not a complete source review and does not accept publication-wide absence.

## Representative gap-extended cDNA

Figure 1E shows the cDNA retaining one transferred adaptor and extending across
the opposite adaptor in the RNA/DNA hybrid. The selected 200-ng route uses the
gap-fill step in published Supplementary Methods pp. 3–4. The diagram applies
the listed A/B sequences to one orientation, with A transferred at the cDNA
5′ end and the complement of B at its 3′ end. This is a representative class.
The mixture composition and the exact bulk primer members and footprints
remain open.

## Cited predecessor scope

The cited Smart-seq2 original (Picelli et al., 2014, “Reverse transcription”, steps 8–10) uses a template-switching first-strand procedure. The SHERRY supplement (“mRNA/DNA hybrid formation”) specifies local changes including removal of the ISPCR tract from the RT primer. The displayed SHERRY handoff is an RNA/DNA hybrid.

## Index-PCR primers (round 2026-12-20-unresolved-primers)

Published SI p.3 names the scSHERRY index PCR primers as "indexed common primers (Vazyme, Cat.No.TD202)" and the bulk route (p.3–4) as "indexed common primers" without a catalogue number. TD202 is the Vazyme TruePrep Index Kit V2 for Illumina, a Nextera-type N5xx/N7xx set. 🟡 The graph therefore declares the standard Nextera-type primers, P5–[i5]–`TCGTCGGCAGCGTC` and P7–[i7]–`GTCTCGTGGGCTCGG`, as inferred standard vendor chemistry with the kit named. The index windows are eight bases, as in Figure S2. The N7xx-type S7 3′ end pairs with the copied Read 2–ME region at the 3′ end of the selected cDNA. The N5xx-type S5 end matches the transferred adaptor A and primes the first copied strand. 🔴 The SI does not print the index members used per sample or the index read cycles.
