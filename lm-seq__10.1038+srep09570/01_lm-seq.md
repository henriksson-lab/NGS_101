# LM-Seq

[Hou et al., A cost effective RNA sequencing protocol for large scale gene expression studies](https://doi.org/10.1038/srep09570), Scientific Reports 2015.

🟢 Sources read: published PMC4381617 main Results/Discussion/Methods, extracted lines55/73/83–95 and original Figure1, PDFp2; published supplement, Supplemental Methods steps1–8 (PDFp2–4) and Table2 first index orderings. The mandatory bundle scraper was run; relevant main91 and supplement480 pointers were checked against these originals. The follow-up reviewed the original NEB E7490S/L instruction manual v1.1 (August 2012), printed protocol pp. 3–4, steps 2–27.

## Selected preparation

🟢 The selected branch starts with100ng purified total RNA and uses NEBNext poly(A) isolation with15µl beads per sample, prewashed twice with100µl2×binding buffer and resuspended in50µl2×binding buffer before adding50µl RNA. Initial binding follows NEB v1.1, steps 5–9. Heat at 65°C for 5 min, hold at 4°C, then allow 5 min at room temperature for binding before a 2 min magnetic separation at room temperature. The source does not assign the occupied RNA molecules. Elution uses8.25µl Elute/Prime/Fragment stock:5µl water,2.5µl5×SmartScribe first-strand buffer and0.75µl20µM HZG883. Heat at85°C7min, cool on ice and transfer an actual6.5µl supernatant off the beads. Beads and untransferred material have separate fates; the selected supernatant carries the pre-added primer into RT.

🟢 Add1µl water,0.25µl100mM DTT,1µl10mM-each dNTPs,0.25µl RNase inhibitor and1µl SmartScribe RT to that6.5µl, giving10µl. Incubate23°C10min then42°C30min. No fresh RT-primer addition is specified here. HZG883 is the reverse complement of canonical small-RNA RA3 plus a random hexamer; its N6 is a priming population, not a UMI. RNA target sequences and actual occupied primer sites are unassigned.

🟢 Add0.5µl RNaseH and0.5µl RNaseA to10µl RT material, making11µl;37°C15min then95°C5min. Add20µl AMPure beads, retain bead-associated material, discard supernatant, wash twice with200µl80% ethanol, dry and elute12µl EB. Transfer10µl; untransferred eluate is unresolved rather than automatically discarded.

## Oligos and a published direction discrepancy

🟢 Main Methods91 gives HZG883 `CCTTGGCACCCGAGAATTCCANNNNNN`; HZG885 `/5phos/AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTddC`; LC056 `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`; index primer `CAAGCAGAAGACGGCATACGAGATnnnnnnnnnnGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA`. The model imports matching canonical sequence bodies. The HZG885 terminal ddC is an appended nucleotide, giving{{= chem.ADAPTER_LENGTH }}nt including its terminal C; it is not a modification that replaces the preceding T. Its5′ phosphate and blocked3′ end are retained on the physical donor. The Table2 first ordering ZH001 supplies index `ttggttaggt`; this is an example, not an assigned study sample. Index choice is a10nt sample identifier, and Table2 contains actual alternatives. Index-read orientation is not inferred from the primer ordering alone.

🟢 Published Figure1 caption, original PDFp2, says the modified oligo is ligated to the **5′ of single-stranded cDNA**. Main Methods91 and Results55 instead specify a donor with5′ phosphate and terminal3′ ddC, ligated by T4 RNA ligase1. Both source descriptions are retained here.

🟡 The model's intended junction is cDNA3′OH to donor5′ phosphate, derived from the disclosed donor ends and ligase reaction. It does not silently adopt the caption's5′ cDNA assignment. Source adapter-end geometry is known narrowly; the complete occupied cDNA, its precise termini and whole ligated product remain unassembled. The local intended-substrate constructor marks the cDNA/end interpretation inferred by default. This direction discrepancy remains unresolved by the capped source pass; no further source or correction was opened.

```
{{scene: chem.adapter_scene()}}
```

## Ligation, amplification and reporting

🟢 SI step4 uses10µl cDNA,3µl10×RNA ligase buffer,9.5µl50%PEG8000,3µl10mM ATP,1.5µl20µM HZG885 and3µl T4 RNA ligase1 stock in30µl;22°C12–16h. Add20µl stop solution (10mM Tris-HCl8.0/15mM EDTA), then90µl AMPure for the50µl reaction. Elute22µl/transfer20µl, add36µl AMPure, elute22µl/transfer20µl. Cleanup is a physical workup with uncertain recovery; unreacted primers, adapter, off-products and copied DNA are not assumed perfectly removed.

🟢 SI step4d makes60.1µl PCR:20µl transferred material,8.5µl water,30µl FailSafe PremixE,0.6µl enzyme,0.5µl20µM LC056 and0.5µl20µM sample-index primer. Program95°C1min,18cycles95°C10s/55°C10s/68°C3min, then68°C7min. Original donor ddC chemistry is not copied onto newly synthesized DNA. The model checks an inferred ligated cDNA consistent with the derived junction direction. LC056 pairs to the 33-base donor body, leaving the terminal ddC outside that footprint. The first copy exposes the complement of the HZG883 tail for the index primer. The resulting duplex reference has both inward-facing sites. The PCR entry shows the conditional single-stranded ligation product with its original ddC, carried through quenching, cleanup and transfer. The two verified contacts on the derived duplex are a separate reference. Actual occupied molecules remain unassigned; the sequencing primers are discussed below.

The graph decomposes the one actual30µl PremixE stock into copresent nucleotide and buffer components; these are not independent fresh additions. An N10 index window denotes the unassigned choice of sample-index primer, not a degenerate synthesis pool.

🟢 Add60µl AMPure to the60.1µl PCR (source calls this1:1), elute22µl and transfer20µl. Quantify a separate aliquot with Qubit/PicoGreen. Indexed pooling is an actual physical operation; other prepared library contributions and pooling amounts are unassigned. The selected less-than48-sample branch uses nominal1:1 AMPure, elutes14µl and transfers12µl. The48/96 option instead elutes27µl/transfers25µl and is not merged into this branch. Pooled Qubit/BioAnalyzer QC consumes separate aliquots; remaining stock/loading allocation is explicit. Main Methods reports HiSeq2500 single-end51base sequencing plus10base index. Alignment, deduplication and expression analysis do not physically purify the library.

## Remaining scope

The source-transcription guard has one narrow local formatting exception for HZG885: its parser strips terminal `ddC` entirely and therefore sees only the33nt body. The model preserves the appended physical C. A local check verifies the whole printed `/5phos/...ddC` ordering against main Methods91, and separate checks enforce the34nt donor and blocked acceptor end. Three other whole graph-input oligos remain under strict text matching. This exception does not validate ligation yield, resolve the caption discrepancy or excuse source transcription changes.

🟡 Which wash series is shortened before final poly(A) elution, complete RNA/cDNA molecules and priming occupancy, end heterogeneity, intended ligation junction applicability, adapter/primer off-products, full PCR products and chosen sample indexes/pool membership remain open. The proposed rRNA-depletion and paired-end adaptations, low-input RT/cycle options and short ligation-time comparison stay outside the selected100ng/overnight/single-end branch. Their mention does not create extra method counts. Predecessor and vendor originals remain ordinary unread targets; no absence claim or second absence audit is made.


## Publication readiness

The study supplement names NEB E7490S/L without a revision. The August 2012 manual v1.1 matches the study's 15 µL bead input, two 100 µL bead prewashes and 50 µL resuspension before adding 50 µL RNA. NEB's revision history dates the increase to 20 µL and added incubation handling to July 2015 (v2.0), after publication. This supports the initial capture procedure, with the exact manual revision used by the authors unassigned. [Historical manual v1.1](https://de.scribd.com/document/136989962/NEB-mRNA-Lisolation-Manual) · [NEB manual revision history, p. 9](https://www.neb.com/-/media/nebus/files/manuals/manuale7490.pdf#page=9)

The historical manual has an initial wash (steps 11–14), elution and rebinding (15–21), a second wash (22–26), and final elution (27). Both wash sets call for two washes per set. Supplementary Methods 1b specifies one wash after binding without identifying the affected set. Step 1c explicitly replaces the final elution with the LM-Seq elute/prime/fragment buffer. The model now shows both wash stages, intermediate elution into the original bead suspension, rebinding, magnetic separation and the LM-Seq-specific final elution. It leaves the count in each wash series unresolved. Neither staging assumption is required to show the shared preparation path.

The bounded recheck covered published Results and Methods (JATS 55 and 89–95), Supplementary Methods steps 1–4, and Table 2 oligo context after rerunning the bundle scraper. The retained cDNA after RNase digestion now shows the HZG883-derived tail and random priming hexamer separately from the unknown copied transcript. Cleanup and the 10 µL transfer retain this structural description. The representative ligation and PCR-input strand reuse those same segments. The model still marks the 3′ acceptor interpretation and ligated product as inferred. [Published article](https://doi.org/10.1038/srep09570)

## Ligation quench and QC measurements

Supplementary Methods step 4b specifies a Tris/EDTA stop before the two
ligation cleanups. The graph treats it as a quench and carries the same
conditional ligation product into cleanup. Steps 5 and 8 distinguish the
individual-library concentration measurement from the pooled-library QC.
The individual aliquot supports the source's PicoGreen or Qubit
alternative. Separate pooled aliquots supply Qubit concentration and
BioAnalyzer size measurements. The pooled stock remaining after those
allocations supplies sequencing. Assay volumes, chosen individual assay
and measured values are unassigned.

## Sequencing primers and PCR labels (2026-12-20)

🟢 Results (PMC4381617 JATS line 55) state that the PCR-introduced 3′ adaptor
"has the index sequencing primer annealing site for Illumina's Small RNA
sequencing primer"; Methods (line 95) report a single 51-base read and a
10-base index read on HiSeq 2500. 🟡 The paper prints neither sequencing-primer
sequence. Under the 2026-12-20 standard-vendor-chemistry rule the readout now
declares the standard TruSeq Read 1 primer (LC056 builds the TruSeq Read 1
site) and the TruSeq Small RNA index sequencing primer
`{{= chem.SMALL_RNA_INDEX_READ_PRIMER }}` from Illumina *Adapter Sequences*,
both marked inferred. Both land computationally on the representative duplex.
The PCR step's visible labels now name LC056 and the Table 2 index primer by
role; volumes and the cycling program are a condition input. Both PCR primer
contacts are printed: LC056 pairs to the HZG885 body on the ligated strand, and
the index primer pairs to the complement of the HZG883 tail that exists only on
the LC056 copy (paired-site view). The sample index remains the Table 2 member
chosen per sample.
