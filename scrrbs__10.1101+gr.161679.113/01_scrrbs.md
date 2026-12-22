# scRRBS — single-cell reduced-representation bisulfite sequencing

Guo H, Zhu P, Wu X, Li X, Wen L, Tang F. *Single-cell methylome landscapes of mouse embryonic stem cells and early embryos analyzed using reduced representation bisulfite sequencing.* Genome Research 23:2126–2135 (2013). [doi:10.1101/gr.161679.113](https://doi.org/10.1101/gr.161679.113), PMC3847781; GEO GSE47343.

## Sources and active scope

🟢 The source-owned graph follows the published defining article, `gr.161679.113_PMC3847781.xml.txt`, Methods “Construction of single-cell RRBS sequencing libraries” lines 103–105 and data processing lines 111–113. The separate sperm MspI/HpaII nested-PCR assay at 107–109 is a validation experiment; its Supplemental Table 5 primers are not assigned to library construction.

The 2015 detailed protocol establishes its own compatible adapter geometry and PCR primers. The original source limits Gu 2011 to bulk RRBS and its cited Supplemental Table 5 to a separate nested-PCR validation assay. The original experiment’s archive supplies the positive evidence for the selected single-cell library below.

Evidence: 🟢 source statement; 🟡 molecular interpretation or derived relation. An unassigned native role records the model boundary, not confirmed publication absence.

## Source construction route

1. 🟢 Pick one mouse cell into 5 µl lysis buffer (20 mM Tris-EDTA pH 8.0, 20 mM KCl, 0.3% Triton X-100). Add 1 mg/ml Qiagen protease and 60 fg unmethylated lambda DNA. Lyse for 3 h at 50 °C; heat-inactivate for 30 min at 75 °C. Mouse DNA and lambda spike-in are independent polymer populations.
2. 🟢 Digest with 9 U MspI in 18 µl for 3 h at 37 °C; source cut notation `C^CGG`. 🟡 The resulting two-base 5′-CG overhang is a local interpretation of that cut, not an adapter assignment. Both mouse and lambda substrates enter digestion.
3. 🟢 Fill and add an extra A to the 3′ blunted ends with 5 U Klenow exo-minus, 1 mM dATP, 0.1 mM dGTP and 0.1 mM dCTP in 20 µl. 🟡 Newly incorporated ordinary dCTP is distinct from any methylated genomic C; it is not a native methylation measurement.
4. 🟢 Ligate “Illumina standard premethylated indexed adaptors” with 30 U concentrated T4 DNA ligase in 25 µl. The model shows the inferred compatible fork for the selected original archive. Exact stock orders, protection positions and adapter concentration remain open.
5. 🟢 Bisulfite conversion: MethyCode kit as printed (Invitrogen), 150 µl, 98 °C for 10 min then 64 °C for 2.5 h. 🟡 Bisulfite deaminates unmethylated C to a sulfonated uracil adduct, which becomes U only after the on-column desulfonation in step 6, while native genomic 5mC and protected adaptor C retain cytosine identity. Former genomic partner strands therefore need not remain complementary. The converted originals are represented separately. The selected strand carries the compatible inferred adapter arms through conversion.
6. 🟢 On-column desulfonation and Zymo-Spin purification with 10 ng tRNA carrier; elute in 30 µl. Carrier RNA is an independent molecular class. The workflow shows capture of the sulfonated molecules, on-column conversion of the adducts to uracil, and elution of the recovered DNA as distinct steps. The column flow-through and washes are excluded; class-specific DNA/RNA recovery remains unresolved.
7. 🟢 First PCR: 50 µl with 1 U uracil-tolerant PfuTurbo Cx, 95 °C for 2 min then 25 cycles of 95 °C for 20 s, 60 °C for 30 s and 72 °C for 1 min. Exact primers and native sites remain unassigned. Its geometry receives the recovered U-bearing population, not a completed canonical amplicon.
8. 🟢 Second PCR: 50 µl with 1 U Phusion, 98 °C for 2 min then 22 cycles of 98 °C for 10 s, 60 °C for 30 s and 72 °C for 1 min. The inter-round transfer fraction, dilution, cleanup and relationship of the two rounds' primer species remain unresolved. The graph exposes this boundary rather than inventing a physical aliquot or cleanup. Second-PCR geometry receives that native transfer population.
9. 🟢 Recover 200–500-bp DNA after 12% native polyacrylamide TBE electrophoresis. Fragment Analyzer checks size and a standard-curve qPCR assay quantifies final libraries; analytical aliquot volumes are unassigned. The graph represents physical gel retention and exclusion without asserting removal of every co-migrating RNA, original DNA or adapter molecule.

## Modified originals and ordinary PCR daughters

🟡 PCR copying does not recreate template 5mC protection, methylated-adaptor chemistry or uracil in ordinary DNA daughters. Converted-site DNA readout is T/A for originally converted C and C/G for retained cytosine, with strand orientation affecting which base is reported. The original U-bearing and protected methylated polymers can still coexist with daughters; their physical recovery through transfer, column and gel steps remains unresolved. The graph preserves those independent populations rather than relabelling all originals as ordinary amplicons.

The selected archive supports compatible TruSeq-class ends, inward-facing Read 1 and Read 2 primer regions, and a six-base CAGATC index interval on the represented daughter. The premethylated stock and acquired index-read schedule remain open.

## Sequencing and computational fates

🟢 The defining article specifies paired-end Illumina HiSeq2000 sequencing. The deposited mates are 101 bases for the selected sample. Instrument cycle counts and index acquisition remain open. Lambda reads provide a bisulfite-conversion reference. Adapter/quality trimming, Bismark alignment to mm9 and the additional lambda reference are computational operations; they do not physically remove molecules from a library.

🟢 Three negative controls omit the cell during picking and are separately carried through library preparation and sequencing to assess contamination. They are described here as independent control preparations, not as physical discard products of the illustrated single-cell lineage. Bulk-cell RRBS and the separate sperm nested-PCR validation are outside this representative single-cell library graph.

## Bounded native-graph migration (2026-10-18, batch 12)

One published original inspected: PMC3847781 JATS Methods lines 103–113, including the separate validation-assay boundary and sequencing/data-processing passages. The mandatory source-bundle oligo scraper produced hits only in the excluded upstream schematic; none was adopted as an original library oligo. A scraper search does not establish absent information.

Removed queued `lib/rrbs.py` source defaults and the canonical adapter/readout detail panels. Local native population constructors now preserve mouse/lambda/tRNA, protected originals and ordinary PCR copies, actual incoming PCR states, source-known physical column/PAGE fates and explicitly unresolved inter-round transfer. Source positive lysis, spike-in, enzymes, reaction volumes, cycles and sequencing platform remain local.

Deferred: full publisher supplement including validation Table 5; Gu 2011 bulk predecessor; full 2015 detailed protocol; matching historical adapter/primer specifications; native ligation/PCR geometry, modified-adaptor positions, run/index cycles, inter-round physical allocation and class-specific recoveries. This capped pass is not a full protocol review or either independent missing-information pass; no publication-wide absence is accepted.

## Inter-round PCR handoff

The defining Methods line 105 specifies two PCR rounds in order. The
handoff now carries forward the first-round molecular state into the
second round. The transfer procedure, exact carried classes and native
primer landings remain unassigned. The first PCR creates ordinary copies
of the converted templates; surviving originals stay a separate class in
the representative view.

## Visible MspI and fill-in geometry

Re-read Guo et al. 2013, Figure 1 and Methods “Construction of single-cell
RRBS sequencing libraries” (JATS lines 103–105), and checked the bundle
scraper's scope. The diagram shows representative mouse and lambda
duplexes bounded by two MspI cuts. The mouse interior uses a paired
placeholder. The lambda example uses positions 760–786 of
[RefSeq NC_001416.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_001416.1?report=fasta)
(including both MspI sites), consistent with the 48,502-bp lambda control
reference described in data processing. The example illustrates digestion and
end preparation before size selection. Its recovery in the sequenced library
was not assessed. The same cut coordinates derive the two 5′ CG overhangs
and the recessed fills. The end-prepared products show new fill-in on
each strand and opposed 3′ dA tails. Fill-in C is unmodified. Native
mouse genomic methylation and exact flank sequence remain unassigned.

The [Invitrogen MethylCode kit manual](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/methylcode_bisulfite_man.pdf),
version A (6 March 2007), pp. 6–7, corroborates the conversion program and
on-column desulfonation. The graph follows the article's Zymo-Spin
and tRNA recovery and study-specific 30 µl elution. The manual's 10 µl
elution is the vendor procedure; the paper reports its actual conditions.

The article's last sentence in Methods line 105 limits the
[Gu et al. 2011 reference](https://doi.org/10.1038/nprot.2010.190) to
the separate bulk-cell RRBS libraries. The 2011 publisher overview and
Figure 4 title corroborate the scope of its bulk adapter diagram, which
does not identify the single-cell reagents. The
[2015 same-team detailed scRRBS protocol](https://www.nature.com/articles/nprot.2015.039)
identifies the 2013 article as its predecessor (reference 17). The publisher
PDF route returned a subscription preview. An accessible
[published article copy](https://www.researchgate.net/publication/274395574_Profiling_DNA_methylome_landscapes_of_mammalian_cells_with_single-cell_reduced-representation_bisulfite_sequencing)
supplies the 2015 Materials, Table 1 and steps 24–31.

## Later scRRBS protocol primer contacts

The 2015 Materials identify TruSeq DNA FC-121-2001 or separately ordered methylated adapters, and QP1 and QP2 for both rounds. Table 1 lists the universal and indexed strands. The separate reference diagram checks both PCR contacts on a derived duplex carrying the 2015 adapter windows. The 2015 recipe describes two bead cleanups after the first PCR and 25 cycles in the second PCR, while the 2013 Methods specifies 22 cycles and leaves the inter-round procedure unassigned. The 2013 Methods do not print the PCR primers or describe a transfer between rounds. Since the ligated adapters are "Illumina standard premethylated indexed adaptors" ending in P5 and P7, the schematic now draws both 2013 PCR rounds with the P5/P7 primers QP1 (`{{= scrrbs.QP1 }}`) and QP2 (`{{= scrrbs.QP2 }}`) of the 2015 protocol, marked 🟡 inferred (2026-12-20); they are also the standard Illumina P5/P7 library primers. The between-round workup stays undescribed in the 2013 source. The original-library archive analysis follows below.

The original single-cell Methods place protease inactivation between
lysis and MspI digestion. The schematic now shows that heat treatment
separately. It also carries the existing Klenow and nucleotide supply
from fill-in into dA-tailing within the same end-preparation reaction.
[Original scRRBS Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3847781/)

## Original mESC Single Cell5 archive, 2026-12-19

GSE47343 identifies GSM1147584 (mESC Single Cell5, SAMN02178366,
experiment SRX286313, run SRR867073) as the 2013 single-cell library.
The submitter describes adapter and quality trimming before alignment.
The archived reads preserve adapter sequence. ENA lists 5,183,527 paired
spots and 1,047,072,454 bases. Each mate checked here is 101 bases.
[GEO GSM1147584](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1147584)
· [ENA SRR867073](https://www.ebi.ac.uk/ena/browser/view/SRR867073)

I retrieved compressed byte offsets 0–2,097,151 from each mate and
checked the first 27,152 complete matched pairs. For read-through,
the prefixes before an opposite primer-region match had to align
as reverse complements with at most two differences and with the
same pre-adapter interval of at least 25 bases. The complete opposite
primer regions occurred in 2,324 Read 1 records and 2,636 Read 2
records. The exact P7-side arm with CAGATC appeared in 157 Read 1
records across 137 distinct prefixes. The exact P5-side arm appeared
in 306 Read 2 records across 273 distinct prefixes. Both full arms
occurred together in 110 pairs across 95 distinct prefixes. In 79 of
those pairs, the starts on both mates agreed with candidate MspI and
bisulfite flank words. Read 1 carried CAGATC in 1,696 of 1,814
records that spanned a matched full primer region and six more bases.

The complete paired read-through comes from short, 25–37-base
pre-adapter intervals. A separate set of 1,030 paired molecules with
79–89-base pre-adapter intervals preserves the first 12–18 diagnostic
bases of both opposite primer regions and meets the same mate-prefix
overlap criterion. Those longer molecules support the class assignment.
They leave the distal bases beyond their read lengths open to inference
from the short molecules. The complete short molecules and partial
longer reads leave the actual PAGE recovery boundary open. The paper's
200–500 bp target remains in the production route.

The inferred fork joins the A-tailed fragment in the represented route.
One illustrative unmethylated mouse strand retains its adapter regions
while its unprotected restriction-site cytosines pass through sulfonated
uracil, desulfonated U and T in the copied strand. Both PCR rounds carry
that reconstructed library, with source-described PAGE and separate
sizing and quantification. The polymer stock orders, protection map,
PCR primer order, transfer workup and index-read acquisition remain open.
The 2015 detailed protocol supplies a compatibility comparison, and
the matched 2013 archive supplies the evidence for the original ends.
[Guo et al. 2013, Figure 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3847781/)
· [Guo et al. 2015, Table 1 and Steps 24–31](https://doi.org/10.1038/nprot.2015.039)
