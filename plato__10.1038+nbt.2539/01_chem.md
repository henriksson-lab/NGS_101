# PLATO: ribosome display and recovered-RNA sequencing

Zhu et al. (2013), **Protein interaction discovery using parallel analysis of translated ORFs (PLATO)**. DOI: [10.1038/nbt.2539](https://doi.org/10.1038/nbt.2539).

This is a capped, incomplete source pass and private operational model. The defining published article and published supplement control the recipe. Associated PMC4110636 is an author manuscript: selected Methods were encountered during retrieval, but are not used to fill published-source gaps. Full equivalence was not established.

## Sources inspected

🟢 Published first-party PDF `source_pdf_a5d474dd04edc863d82f.pdf.txt`: printed title/DOI and main approach, especially lines43–65. 🟢 Published `nbt.2539_41587_2013_BFnbt2539_MOESM14_ESM.pdf.txt`: Online Methods, ribosome display/precipitation and mRNA preparation/Illumina sequencing/analysis (100–251). The mandatory scraper found69 candidates in the published SI; pointers were checked in those Methods. No primer body is adopted from a collapsed hit.

Published Supplementary Table 4 (MOESM15, the workbook section
“Primers for PLATO system”) gives TolA100RT, Adaptor-(dT)24, P5-PRDREV,
INDEX and the custom read primer. The inferred copy uses a 24-base
contact within the cDNA dA tail. Adaptor extension copies the PRDREV
interval for P5-PRDREV. A copy through the adaptor-derived interval
then supplies a contact for INDEX. The overlapping PRDREV and attB2
orders support the full custom read-primer contact on this conditional
duplex. The full tail length, native contact occupancy and ORF junction
remain open.

## Molecular and operational scope

🟢 Stop-codon-free full-length ORFs are displayed through noncovalent mRNA–ribosome–protein association. This differs from covalent puromycin display. A source display population retains RNA as its encoding polymer when EDTA disrupts the ribosome; newly synthesized cDNA is a separate molecular class.

1. Source Gateway LR constructs and T7B/TolAk PCR produce linear ribosome-display templates. Purified18super-pools are combined equally by DNA weight, transcribed with T7Ribomax, and RNA purified with RNeasy. Detailed recovered bacterial/backbone geometry is unassembled.
2. RTS100E.coliHY translation is30°C15min. An actual12.5µL aliquot is diluted in cold RD selection buffer; the remaining translation preparation has an explicit unresolved allocation. After14000g5min4°C, the supernatant is transferred and sediment is removed.
3. Selected prepared/blocked bait beads bind the displayed population at4°C6h. Six500µL washes physically remove wash fractions. No perfect binding or retained-purity prediction is made. The model keeps prepared bait manufacture coarse instead of assigning one source application's chemistry to all baits.
4. EB20 containing20mMEDTA disrupts complexes at37°C10min. Release itself does not discard beads, proteins or RNA. Source RNeasy purification follows.
5. Recovered RNA is fragmented with NEBNext magnesium at94°C3min, Spin-50 cleaned and copied with SuperScriptIII/TolA100RT. ExonucleaseI37°C30min acts before RNaseH37°C30min; digestion remnants stay until QIAquick purification. These are source operations, not a computation of nuclease specificity or yield.
6. TdT polyadenylates **cDNA3′ ends**, followed by QIAquick purification. Adaptor-(dT)24 receives one extension cycle before P5-PRDREV and the additional PCR mixture are added for30cycles. This order is distinct from adding both primers initially.
7. Purified firstPCR material supplies100ng to a second10cycle P5-PRDREV/INDEX PCR. The secondPCR is purified, a separate analytical qPCR aliquot quantified with P5/P7_2, and production libraries combined equally. Analytical material does not become the sequencing substrate.

🟢 Published acquisition is HiSeq2000 multiplex single-end50 cycles with custom PRDREV-attB2-SP. Seven-nucleotide barcodes distinguish source samples; they are not UMIs. ORF assignment and normalization are computational analyses, not physical DNA changes. Full primer landing/library strand geometry is unassembled.

## Open reading and ancestry

The published Supplementary Table 4 workbook, “Primers for PLATO
system,” confirms the complete Read 1 primer order and the INDEX primer’s
seven-base barcode window. The custom Read 1 primer is
`CTCTTCAGCTTGCTTCTGAAGCTTGACAACTTTGTACAAGAAAGTTGG` (5′→3′).
The Online Methods confirm single-end 50-cycle acquisition. The exact
barcode member, native read-primer footprint, directly cited RD backbone
methods, and historical kit details remain open. The publication explicitly builds a Gateway-compatible vector from a ribosome-display backbone (SI OnlineMethods); this is a component-level inheritance claim, not evidence that an existing PhIP-Seq or modern ribosome-display recipe applies. No unverified catalogue ancestry edge is proposed. No missing-information or whole-protocol completion claim is made.

The published Supplementary Online Methods specify Platinum SYBR Green qPCR SuperMix and a P5/P7_2 primer mixture for the 7500 Fast library measurement. The graph assigns the two primer roles to one analytical stock and retains the production library separately for the HiSeq pool. Native study amplicon contacts and stock primer occupancy remain open.

## Publication review, 2026-12-21

🟢 The complete published Table 4 (MOESM15, "Primers for PLATO system") was
re-read. T7B, TolAk, P5 and P7_2 now carry their printed sequences in the
graph, alongside the TolA100RT, Adaptor-(dT)24, P5-PRDREV, INDEX and
PRDREV-attB2-SP orders. The second PCR is drawn with both printed primers:
P5-PRDREV pairs to the copied PRDREV interval and INDEX pairs to the copied
adaptor handle. The first PCR uses the Adaptor-(dT)24 left over from the
single-cycle extension as its reverse primer.

🟡 The adaptor handle `GTGACTGGAGTTCAGACGTGT` is the 3′ end of the standard
TruSeq Index 1 primer site. The page therefore shows that primer as a
candidate contact for the seven-base sample barcode. This is inferred under the
standard-chemistry rule. The paper reports a "multiplex single-end" run but
does not give the index cycles or barcode members.

🟡 The cited ribosome-display backbone (ref. 5: Amstutz, Binz, Zahnd &
Plückthun 2006, *Cell Biology: A Laboratory Handbook*, 3rd ed., Vol. 1,
497–509, Elsevier) was not read. It describes the plasmid from which pRD-DEST
was built, so the T7B/TolAk sites and the spacer between TolA100RT and PRDREV
are not placed on a template. The sequenced amplicon starts at the printed
PRDREV site, so this interval is not part of the readout. The chapter is
therefore judged outside the procedural scope of the sequenced library (user
decision, 2026-12-21; recorded in the source review).
