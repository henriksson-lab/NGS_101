# Pt-seq: platinum-DNA adduct mapping

Shao et al. (2025), **Pt-seq unveils the genomic binding pattern of platinum-based drugs**, ScienceAdvances11:eadx6809. [Published original](https://doi.org/10.1126/sciadv.adx6809). This is platinum Pt-seq, not the phosphorothioate PT-seq homonym.

🟢 Inspected three originals: published main PMC12571083 Results111–113/Methods193–205; published supplement FigS1, originalpage2 rendered; TableS1 workbook, originalcellsA5:C11 inspected directly. The cap is closed. Other workbook sheets/model/qPCR/target-validation oligos remain unreviewed for adoption. Mandatory primer scraper yielded38 candidates in2 sequence-positive files; relevant TableS1 oligos were checked in the original, not adopted from the scrape.

🟢 The library suppresses background using a restriction-site adapter and protected ends. After Pt antibody enrichment, primer extension can stall at a Pt adduct; non-stalled background can instead form the duplex restriction site. SbfI digestion and exonuclease processing are genuine physical preparation steps beyond a generic Damage-seq or cisplatin-seq analysis. The graph does not equate predicted stall specificity, antibody specificity or phosphorothioate resistance with perfect enrichment.

Source ordering oligos, verbatim sequence and separately printed modifications:

- 1st-Y-Adaptor-U: `T*T*T*T*T*T*TTTCCTGCAGGGCTCTTCCGATC*T` — Phosphorothioate.
- 1st-Y-Adaptor-B: `GATCGGAAGAGCACACGTCTGAACTC*C*A*G*T*C*A` — 3`NH2 C7/5`P/Phosphorothioate.
- primer_extension: `GACTGGAGTTCAGACGTGTGCTCTTCCGATCT`.
- 2nd-Y-Adaptor-U: `ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNNN` — 3`NH2 C7.
- 2nd-Y-Adaptor-B: `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT` — 3`NH2 C7/5`P.
- Universal Primer: `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGAC`.
- Index Primer: `CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT`.

The inventory retains internal phosphorothioate bonds, nucleotides after the final star, five-prime phosphate and three-prime NH2 C7 blocks as distinct properties. Only the first-adapter12bp core is paired by Scene; unpaired arms and terminal modifications remain in the separate full oligo inventories. This is not a drawing of complete Y-adapter ligation geometry. The second-adapter6N window has no adopted UMI function. The Index Primer6N sample window has structured sample-index meaning, with the actual index choice unassigned. The main paper's UMI processing belongs to separate HGPRT validation sequencing and is not imposed on genomic Pt-seq.

🟢 Selected source preparation: extracted500–1000ng genomic DNA →CovarisS220 median300bp fragmentation →physical addition of1ng independently prepared model sequences →NEBE7546 endrepair/dA-tail component →NEBE7595 first-adapterligation →denature/ice →save nonimmunoprecipitatedinput at−20°C separately →antiPtDNAantibody1µg overnight4°C →BSA/PBS-blocked DynabeadsProteinG2h4°C →three IP washes →proteinaseK56°C2h elution and source purification.

The model-sequence stock is an explicit input boundary: species, Pt-adduct composition and native versus model fraction remain unassigned. Actual model preparation/orthogonal MALDI/ICP-MS experiments are not silently inserted into production. The selected genomic extraction boundary does not assign a drug, cell type or sequencing platform to a particular specimen without evidence.

🟢 RecJf plus exonucleaseI digestion →Q5 primer extension →exonucleaseI primer digestion →denature/ice →second adapter/T4DNA ligase/PEG8000 at16°Covernight →Q5two-cycle preamplification →1.2×AMPure →FIRSTSbfI37°C1h →1.2×AMPure →Q5six-to-eight-cycle amplification →SECONDSbfI →final1.2×AMPure. The second digest's incubation conditions are not restated in Methods and remain unassigned. No cleanup is invented between exonucleases, extension, second ligation or the first two cycles; digest fragments and surviving substrates remain until source physical separation. No PCR is added after the second SbfI digest.

🟢 The study reports separate Qubit and TapeStation measurements and paired-end 150-base sequencing on NovaSeq 6000, MGISEQ-2000 or MGISEQ-T7. The human-cell deposits (for example GSM8792837 / SRR32330872, wild-type A549) list MGISEQ-2000RS; the conversion of this Illumina-format library for DNBSEQ is not described. The schematic therefore follows GEO GSM8792843, wild-type CHO cisplatin replicate 1, whose run SRR32330866 lists Illumina NovaSeq 6000 and stores two fixed 150-base reads. Its extract protocol is identical to the A549 record. The Methods describe read trimming and exclusion of reads with a 5′ SbfI site before alignment. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8792843) · [SRA run](https://www.ncbi.nlm.nih.gov/sra/SRR32330866)

## Hold review, 2026-12-20

🟡 End preparation and first ligation. The current NEBNext Ultra II End Repair/dA-Tailing Module E7546 manual (v4.0 9/22) states that the module produces 5′-phosphorylated, 3′ dA-tailed ends; the Ultra II Ligation Module E7595 manual (v4.0 9/22) supplies ligation master mix and enhancer, is optimized for E7546 products and accepts customer-supplied adaptors. Under the 2026-12-20 standard-vendor-chemistry rule these current revisions are used, marked inferred. The Table S1 first adapter's u strand ends in a phosphorothioate-protected 3′ dT, so the model draws a cohesive dA/dT ligation: the fragment 3′ dA joins the b strand's 5′ phosphate and the u strand's 3′ dT joins the fragment 5′ phosphate, giving a doubly adapted fragment with PS-protected 5′ T9 arms and amine-blocked 3′ arms (the exonuclease protection described in Results 113). The extension primer's 3′ T pairs with the dA tail, so the copy begins at the first insert base.

🟡 Second ligation. Figure S1A and Table S1 support a splinted single-strand ligation: the amine-blocked splint's random N6 3′ region can pair with the stalled copy's 3′ end beside the 5′-phosphorylated donor. The register and occupancy remain open; the N6 is not ligated into the product and has no identifier role.

🟡 Readout. The Table S1 universal and index primers, traced through computed extensions, build a TruSeq-format single-index library: P5 – TruSeq Read 1 site – copied genomic interval – TruSeq Read 2 site – six-base sample index – P7. Standard TruSeq Read 1, Read 2 and Index 1 primers (Illumina reference sequences) land on it; Read 1 begins at the copied stop-site end beside the adduct and Read 2 at the sheared fragment end. Index-read acquisition is not reported and stays unassigned.

🟡 Cited predecessors. Results 113 credits Paired-seq 2019 (ref. 17, doi:10.1038/s41594-019-0323-x) and Paired-Tag 2021 (ref. 18, doi:10.1038/s41592-021-01060-3) only as inspiration for the restriction-site "library dedication" strategy. Pt-seq supplies its own adapter orders and digestion procedure, so these are design attribution, not procedural inheritance, and do not supply chemistry here. No Pt-seq read deduplication is described; UMI handling belongs to the separate HGPRT target sequencing.

🟢 Methods ref. 52 (Karpova & Umemori 2016, "Protocol for Methylated DNA Immunoprecipitation (MeDIP) Analysis", Neuromethods 105:97–114, doi:10.1007/978-1-4939-2754-8_6) was read on 2026-12-20 in the user-supplied volume (`user_pt-seq-platinum_978-1-4939-2754-8.pdf`, chapter 6; text lines 5469–6457). Relevant parts: §2.1 materials (10× IP buffer = 100 mM sodium phosphate pH 7.0, 1.4 M NaCl, 0.5% Triton X-100; Dynabeads Protein G 10004D; 0.1% BSA/PBS; proteinase K digestion buffer 50 mM Tris-HCl pH 8.0, 10 mM EDTA, 0.5% SDS) and §3.3 steps 16–36: denatured DNA (100 °C, 10 min, ice) with antibody in 1× IP buffer for 2 h or overnight at 4 °C; beads (20 µl per IP) prewashed twice in 0.1% BSA/PBS for 5 min and resuspended in 1× IP buffer; capture 2 h at 4 °C; three 400 µl 1× IP buffer washes; proteinase K at 56 °C for 2 h; column purification. Pt-seq follows this for the bead step it cites and keeps its own anti-Pt antibody (ab103261), overnight binding and "freshly made elution buffer"; the chapter uses anti-5mC. The IP-buffer composition is drawn from the chapter as the cited procedure. The held item `medip_ip` is discharged and the page now carries the completion marker. No further paper is needed.

## PCR audit

The representative second-adapter ligation product contains a compatible universal-primer region and an extension-primer-derived interval. The indexed primer can bind a complementary copy of the latter. The later PCR takes the selected preamplified material after restriction digestion and cleanup. Exact ligation junctions and off-products remain open.

The published genomic-library Methods describe ligating the second adapter to
single-stranded DNA before the first PCR. After cleanup and SbfI treatment, the
second PCR receives the retained preparation, including amplified duplexes.
The two local matches computed from Table S1 are shown separately in the model.
The indexed primer's match requires a complementary copy of the
extension-primer interval. The actual joined strands and occupied sites remain open.

## Founding PCR copies in the lesion-stalled route

Supplementary Figure S1A and Table S1 support a selected second-adapter junction. The printed second-adapter strands pair over 33 bases. The 5′-phosphorylated B strand can join the stalled copy’s 3′ end, while the U strand presents the six variable bases at its 3′ end. Those variable bases remain unassigned to a molecular identifier.

The revised reference follows the selected ligated single strand. The universal primer pairs through a 20-base terminal footprint and its first complete extension copies through the original 32-base extension primer. That computed first product supplies the indexed primer’s 32-base site. The indexed founding copy carries the six-base sample index printed within the indexed primer. The inferred selected duplex keeps this copy through the two SbfI steps and exposes both primer contacts after the first cleanup. Its survival is conditional on the unknown genomic insert having no accessible SbfI site. The schematic shows the SbfI-susceptible background in separate groups. The exact genomic stop, native junction population and sequencing contacts remain open. The cited method dependencies still block raw-read inspection.
