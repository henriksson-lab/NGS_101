# ProximID: intestinal 384-well plate route

Boisset et al., *Mapping the physical network of cellular interactions*, Nature Methods 15, 547 (2018), DOI 10.1038/s41592-018-0009-z.

## Sources read

- 🟢 Published version of record, [Hubrecht-hosted typeset PDF](https://www.hubrecht.eu/app/uploads/2017/11/NATURE_METHODS2018.pdf) (`source_pdf_76822819afb96a65aaa6.pdf`, fetched 2026-12-21). Methods p. 8: cell preparation, "CEL-Seq library preparation, clustering, and differential gene expression". The nature.com page itself serves a subscription preview; the hosted PDF is the publisher's typeset article, not an accepted manuscript.
- 🟢 Published SI1 (Figures 1–8, analysis and FISH validation) and SI2 (reporting summary: mouth-picked doublets/triplets, counts). The 120 MB SI3 zip is supplementary software/data, outside the library chemistry.
- 🟢 Muraro et al. 2016, Cell Systems, [author-hosted article](https://www.hubrecht.eu/app/uploads/2017/11/CELLSYSTEMS2016-1.pdf), STAR Methods p. e2 (ref. 38 of ProximID, cited for the 384-well plates).
- 🟢 Hashimshony et al. 2016, CEL-Seq2, [Additional file 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4848782/#MOESM4) (reagents, RT primers, library preparation), cited by Muraro.
- 🟢 GEO GSE89379 family SOFT (processing records), SRA SRX3161822–24.
- 🟢 Illumina Adapter Sequences #1000000002694 v00 p. 18 (TruSeq Small RNA RA5, RTP, RP1, RPI1–48) and v22 (Small RNA Sequencing Primer).
- `scrape_primers.py` run on the ProximID bundle; the article prints no oligo sequences.

## Preparation shown

ProximID Methods p. 8: bone marrow and fetal liver structures were picked into TRIzol and processed with CEL-Seq "as previously described" (ref. 20, Grün et al. 2015). Intestinal crypt doublets or triplets were mouth-pipetted into 384-well plates holding ERCC spike-in, IGEPAL, RNase inhibitor and dNTPs under mineral oil, "further processed as previously described" (ref. 38, Muraro et al.). The page follows this intestinal plate route; the TRIzol bone-marrow route is a separate preparation and is not drawn.

🟢 Muraro STAR Methods p. e2: after lysis, RT and second-strand mixes are dispensed, wells are pooled, the aqueous phase is separated from the oil and transcribed in vitro. "The CEL-Seq2 protocol was used for library prep. Primers consisted of a 24 bp polyT stretch, a 4bp random molecular barcode (UMI), a cell-specific 8bp barcode, the 5′ Illumina TruSeq small RNA kit adaptor and a T7 promoter." Libraries "were then prepared with the TruSeq small RNA primers (Illumina)" and sequenced paired-end 75 on NextSeq.

🟢 GSE89379 processing (intestinal ERCC samples): "the first eight bases correspond to the cell specific barcode followed by 4 bases representing the unique molecular identifier. The remainder of the left read contains a polyT stretch followed by few (<15 transcript derived bases)." The right mate maps to genes.

## Capture primer (inferred handle)

🟡 The plate primer is not printed. The model draws 5′-[leader]-T7 promoter `TAATACGACTCACTATAGGG`-[0 or 6 nt]-`{{= chem.RA5_SHARED }}`-N8 barcode-N4 UMI-T24-3′. The T7 promoter and the RA5 3′ interval are copied from the CEL-Seq2 RT primers (Additional file 4, lines 51–146: `GCCGGTAATACGACTCACTATAGGGAGTTCTACAGTCCGACGATC…`). The 20-base interval is common to the full TruSeq Small RNA RA5 (`{{= illumina.TRUSEQ_SMALL_RNA_RA5 }}`) and to the shortened CEL-Seq2 form, so the six-base `GTTCAG` extension is shown as an open placeholder. The barcode-then-UMI order comes from GSE89379, which differs from the CEL-Seq2 UMI-then-barcode order; the widths come from Muraro.

## Library preparation (CEL-Seq2, inferred)

🟢 CEL-Seq2 Additional file 4: aRNA fragmentation, RNAClean XP, RT with randomhexRT `GCCTTGGCACCCGAGAATTCCANNNNNN`, PCR with Illumina RP1 and an indexed RPIX in Phusion HF master mix, two AMPure XP cleanups, Qubit and Bioanalyzer.

🟡 RP1 (`{{= chem.RP1 }}`) pairs over 15 bases of the copied RA5 interval at the cDNA 3′ end; RPIX pairs over 21 bases with the copied randomhexRT tail. The model stages the three primer extensions and checks that the completed strand equals the declared library. RP1 restores the full RA5, so the final library is the same for either primer form. The RPIX index member is unassigned (N6).

## Read layout

🟢 NextSeq 500, nominal paired 75 (GEO); archived mates vary around 75 bases.
🟡 Read 1 uses the Illumina Small RNA Sequencing Primer `{{= chem.SMALL_RNA_READ1 }}` (compatible; not named by the study): cycles 1–8 well barcode, 9–12 UMI, then poly(T). Read 2 is drawn from the RPI arm into the random-primed end. An index read is not reported; Index 1 stays unassigned.

## Open questions

- Exact plate primer order (leader bases, presence of `GTTCAG`), and the 96 well-barcode members (GSE89379 `cel-seq_barcodes.csv`, not drawn).
- RPIX index member per plate; index acquisition.
- The TRIzol bone-marrow/fetal-liver route (Grün et al. 2015 CEL-Seq) is not modelled.
- No public reads were sampled.
