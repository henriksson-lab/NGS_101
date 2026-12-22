# CIDER-Seq

## Sources read

🟢 `nar_gky914_PMC6344846.xml.txt`: Published defining original DOI10.1093/nar/gky914; analyticalMethods67–95/Fig1 and abstract/intro boundary. Biologicalengineering/field procedures not modeled.

🟢 `nar_gky914_supp_gky914_supplemental_files.pdf.txt`: PublishedSI title/DOI association; Table1assayprimer scope/Table2SMRTcellorganization and Fig8analyticalenrichmentcontrols. Reference-protein inventory is not a DNA adapter original.

Capped source pass: at most10minutes/3originals, defining original and chemistry supplement before linked sources. No full source review, two-reader absence audit or finished-publication claim.

## Analytical preparation scope

🟢 This is the original2018online/2019issue analytical circular-DNA sequencing method, applied to extracted total DNA. The model neither engineers nor alters organisms. Original total DNA contains circular and linear species; it does not begin as a purified single circle or assume only one genome/sequence. Initial BluePippin0.75%gel selection collects0.8–5kb material. Random exo-resistant-primer/Phi29 amplification30°C18h and65°C2min stopping precede sodium-acetate/ethanol precipitation. Exact random-primer length/PS inventory is unreviewed. “PCR-free” here still includes RCA; native circles and amplified copies remain distinct molecular classes.

🟢 Phi29 debranching proceeds **without adding primer**,30°C2h/65°C2min, followed by precipitation. S1nuclease37°C30min is stopped withEDTA/70°C10min; released/digested branch residues remain until the next precipitation. T4DNApolymerase/E.coliDNApolI25°C1h/75°C20min repair precedes alkaline phosphatase37°C10min/75°C5min and1.5xKAPAPureBeads cleanup. No exact universal debranched product, cleavage position, terminal distribution or ideal linear-DNA depletion is invented.

## Historical library and fractions

🟢 Main93 specifies SMRTBell Barcoded Adapter Complete PrepKit96 (100-514-900), including T4DNApolymerase/PNK end repair, blunt ligation of barcoded adapters, a pool of9libraries, and exonuclease treatment. Source kit/primer/hairpin/barcode sequences, enzyme inventory and intermediate recovery geometry remain unreviewed; final preparation is not assembled from a modern PacBio template or the separate synthetic5hmCSMRT oligos.

The original has actual post-enrichment>3kbSS and NSS fractions. Table2 identifies Cell4 as the same Cell1samples without post-enrichment size selection, and includes barcoded material from other projects. The graph retains the separate comparison fraction, source pool, exonuclease operation and optional BluePippin selection. Main93 describes pooled9libraries, then “one aliquot of each barcoded library”; exact per-library versus pool routing/timing is left an opaque source-qualified allocation boundary. It is not silently forced into a precise commutative physical split. Exact intermediate exonuclease-debris recovery remains unassembled rather than disappearing on digestion.

🟢 Bioanalyzer/QubitQC consumes separate analytical material; the graph retains the production-library remainder for P6DNA/polymerase BindingKit2.0. Exact analytical aliquot amount is unassigned. These precede actual PacBioRSII/SMRTCellv3.0, MagBead loading and360minmovie acquisition. Native circular template is not identical to a repaired/RCA concatemer or final topologically circular SMRTbell. Computational DeConcat/CCS/read filtering reduces or interprets sequences; it does not physically cut template DNA or delete native circle bases. The semi-quantitative assay primers in Table1 are not sequencing adapters.

## Version and ancestry boundaries

The2017preprint automatically discovered by retrieval is superseded; no preprint chemistry imported and no request to reacquire it for this published pass. The later2020detailed protocol DOI10.1038/s41596-020-0301-0 and its2022correction are not counted as defining originals or merged into this2018 recipe. Main explicitly invokes randomcircleamplification predecessor ref7 and ploning ref11; their exact originals/component geometry remain unreviewed. Recorder/endpoint resemblance to eccDNA Circle-Seq or R2C2 is not inheritance. Historical PacBio kit sources are ordinary deferred originals; full source review is in progress.

## Actual access history

- https://www.biorxiv.org/content/10.1101/168724v3.supplementary-material — supplementary page; HTTP 0
- https://www.biorxiv.org/content/10.1101/168724v3.full.pdf — biorxiv full text, v3; host cool-down after HTTP 429 (3.5 h left; not requested)

Actual availability is source-specific. Superseded preprint failures, simulation movie gates and resolved alternate-route main failures are not requests for irrelevant duplicates. Zero scraper hits or uninspected tables never establish missing chemistry.

## Local validation

The source-owned graph is incomplete and has no page builder or finished marker. Exact sequence geometry remains unassembled. Local checks distinguish physical workup/copy classes and independently preserved fractions. Canonical source guard can report zero eligible exact strands; that is not complete oligo validation.


## Bounded publication review — 2026-10-30

Actual analytical stock allocations are now explicit: 5µg total nucleic acid for initial size selection, 5µL selected template for RCA, 10µg amplified DNA for debranching, and approximately 200ng per sample for barcoded library production. Each leaves an untransferred stock remainder with amount unassigned; these source quantities do not establish a recovered concentration or normalize one another. RCA receives separate actual Phi29, pyrophosphatase and dNTP contributions rather than a combined catalyst label; repair likewise receives separate T4 DNA polymerase, E.coli DNA polymerase I and dNTP contributions, with no asserted premix. The repaired-stock Qubit analytical aliquot is typed QC and does not return to production. Actual selected contributions from the represented barcoded preparation and the aggregate other eight preparations feed the source pool of nine, leaving stock remainders. Their individual identities/amounts remain unassigned; no additional biological sample is cloned from a representative sequence. A selected loading contribution and untransferred stock remainder follow the P6-bound library stock. Existing final analytical QC remains distinct from production. The source SS/NSS per-library versus pool routing uncertainty remains explicit; no invented precise split or source correction is imposed. Original required `pending` historical SMRTBell/P6, SO181 modified-order and full source/library obligations remains unchanged and uncovered; no modern kit or 2020/2022 protocol/correction inheritance occurs.

No further originals were read or acquired during implementation. Normal publication gates remain unsatisfied, with original required source scopes intact. No missing-information claim is accepted.

## Host circular DNA scope

The published section “Identification of cassava endogenous episomal circular
DNA” identifies host-matching circles by reanalyzing reads from SMRT cells 2
and 3. Supplementary Table S4 reports the resulting host sequences. The
samples came from the mixed study libraries described in the extraction
Methods, so the host result establishes a computational subset of that data.
A separately prepared host-only analytical input and physical readout are
unverified.
[Published host analysis and extraction Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6344846/)


## Rebuilt model — 2026-12-21

The graph and page were rebuilt (`tools/chem.py`, wrapper-free). The 2018 hold on historical PacBio
kit identities is discharged under the 2026-12-20 vendor-chemistry rule: the standard SMRTbell
hairpin is drawn from `lib/pacbio.py` as inferred, with the Barcoded Adapter Complete Prep Kit-96 and
P6 binding kit 2.0 named. The random primer SO181 is described by the vendor product page as a
mixture of random oligonucleotides with two 3′-terminal phosphorothioates (the article's Results call
them random hexamers); it is drawn as an N6 placeholder plus a protected 3′ end. The 96-kit sample
barcodes and each sample's assignment are not printed in the study and are not drawn. The
exonuclease treatment is drawn as the standard closed-template enrichment; its debris is a waste
fraction without quantified recovery.
