# EndoVIPER-seq

Knutson et al. (2020), *Selective enrichment of A-to-I edited transcripts from cellular RNA using Endonuclease V*. [Defining article](https://doi.org/10.1021/jacs.9b13406).

The published JACS version and its Supporting Information were read on 2026-12-22 (user-supplied PDF and SI 001/002). The published Experimental Section prints the same native route as the earlier-used author manuscript NIHMS1587417 / PMC7286354; the model now cites the published version. No information is declared absent.

## Inspected source and boundary

🟢 Main Methods96 describes a sequencing preparation distinct from the synthetic oligo binding/cleavage assays76 and gene-specific Sanger/qPCR validation92. EndoV–MBP recognizes inosine-containing RNA in calcium-supported conditions rather than deliberately generating EndoV cleavage ends. Glyoxal modification suppresses RNA structure; magnetic anti-MBP capture enriches RNA fragments before glyoxal removal and RNA-seq. Biological samples and supporting protocol versions are not additional methods.

## Selected preparation

🟢 Begin with 2µg human brain mRNA. Fragment with the NEBNext Magnesium RNA Fragmentation Module for one minute at94°C, then ethanol precipitate. React fragmented RNA in100µl containing50% DMSO and6% glyoxal at50°C for one hour and precipitate again. Quantify the resuspended pellet by NanoDrop. The source allocates500ng to each of two frozen RNA-seq comparison tubes and500ng to each of two EndoVIPER tubes. These are actual parallel aliquots; recovery and any remaining stock are unassigned.

🟢 For each enriched tube, incubate500ng in250µl with100nM eEndoV and120U RNasin Plus in1×EV binding buffer for30minutes at room temperature. Main76 defines the optimized binding buffer as19mM Tris,100mM NaCl,1mM CaCl2,15µM EDTA,150µM DTT,0.025% TritonX-100,30µg/ml BSA,7% glycerol,pH7.4. The MBP-tagged protein is a recognition reagent here, not an inferred nuclease reaction.

🟢 Wash300µl anti-MBP magnetic bead slurry separately with EV wash buffer; combine with the RNA/protein preparation and rotate for two hours at room temperature. Discard the actual unbound supernatant. Wash the beads three times with500µl EV wash buffer. Elute bound RNA in200µl EV elution buffer at95°C for10minutes. Main76 defines the optimized wash buffer as19mM Tris,100mM NaCl,1mM CaCl2,7% glycerol,pH7.4 and elution buffer as0.5M TEAA,pH8.6,47.5% formamide,0.01% SDS.

🟢 Collect the elution supernatant and remove residual beads with the source-described0.22µM microfuge spin filter (unit retained as printed, not repaired). Purify using Monarch RNA Cleanup. To remove remaining glyoxal adducts, incubate in100µl50% DMSO/137mM NaCl/2.7mM KCl/8mM Na2HPO4/2mM KH2PO4,pH7.4 for two hours at65°C, ethanol precipitate and resuspend. Exact adduct occupancy, complete removal and recovery are not established by the graph.

🟢 Assess starting, fragmented comparator and enriched RNAs with Bioanalyzer/6000 RNA Pico. Use8ng of each RNA-seq and EndoVIPER replicate for SMARTer Stranded Total RNA-Seq Kitv2–Pico Input library preparation with standard8-base i5/i7 indexes. Sequence on NextSeq550 with paired150-base reads. Whole kit oligos, RT/PCR intermediates, actual index values and complete read geometry remain unassembled; no predecessor constructor or present-day kit recipe is imported.

🟢 Main100 describes computational HEADCROP3 on read2, attributed to the PicoV2 template-switching oligo, followed by mapping/deduplication. This is read processing, not physical removal of three RNA bases or evidence of a molecular UMI. Main92 gene-specific primers are analytical validation oligos and are not substituted for kit sequencing primers.

## Named kit’s cDNA handoff

The [Takara Bio SMARTer Pico Input Mammalian v2 guide, revision 050619](https://hpap.pmacs.upenn.edu/assets/workflow/Islet%20Molecular%20Phenotyping%20Studies/Total%20RNA-Seq%20Kit%20v2.pdf) documents the standard kit handoff in Figures 1–2 and sections V.A–F. Random priming and template switching produce first-strand cDNA with primer-derived sequence on one side and sequence copied from the SMART adapter on the other. The first PCR uses those two handles to append indexed Illumina ends. The standard kit then purifies the PCR products and cleaves ribosomal cDNA with ZapR v2 and R-Probes v2. The uncleaved indexed molecules retain both primer sites and supply the template for the final PCR with universal primers. The final PCR thus amplifies the indexes already attached in the first PCR.

This is the standard order for the named kit. The defining study identifies already-fragmented brain mRNA inputs but leaves the exact kit manual revision, any further fragmentation, any deviations from the standard cDNA depletion route, and actual index values unverified.

## Open scope

Synthetic oligo/hairpin assays, glyoxal chemical atom maps, complete RNA/adapter/library molecules, per-step off-products, exact historical kit internals and read landing are outside this capped model. No information is declared absent.

🟢 **Published internal discrepancy.** The published Results (Figure 4 benchmark paragraph) say libraries were prepared from “∼4 ng” of each RNA-seq and EndoVIPER-seq mRNA, while the published Experimental Section says “Eight nanograms of each RNA-seq and EndoVIPER-seq RNA replicate”. The author manuscript has the same pair. The model uses the detailed Experimental Section 8 ng; the amount actually used is unresolved and does not change the molecular route. The page shows this as a source discrepancy.

🟢 The published Experimental Section cites “(Figure S6)” for the Bioanalyzer size distributions; the SI list and Results assign them to Figure S8. This cross-reference error is registered in `catalogue/published_discrepancies_extra.tsv`.

The [published workbook](https://doi.org/10.1021/jacs.9b13406.s001) labels Table S15 as a list for trimming reads. It includes reference sequences from several library families. It does not assign an adapter strand or an index to a physical EndoVIPER library. The workflow distinguishes RNA binding by MBP–eEndoV in calcium buffer from the subsequent magnetic bead capture.

## Named Pico v2 library reference

The period Takara guide places index addition in the first amplification
after template switching, followed by ZapR treatment and a finishing
amplification. The reference attaches the study's i5 and i7 contributions
to that first amplification. Selected oligo members, native contacts and
the final published study Methods remain open.
[Takara v2 Pico Input Mammalian guide, Fig. 1 and §V](https://hpap.pmacs.upenn.edu/assets/workflow/Islet%20Molecular%20Phenotyping%20Studies/Total%20RNA-Seq%20Kit%20v2.pdf)

The authors’ detailed protocol Basic Protocol 3 and Figure 7 identify the GGG/CCC template-switch junction for the named Pico v2 kit. The private regional model carries this motif from the selected first-strand synthesis into both amplification stages and the library handoff. The eight-base index members, full oligo orders and original input amount remain open. [Knutson and Heemstra 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7313397/).

## Final library (inferred from the kit manual)

🟡 Guide 050619 Fig. 3 states that the 3′ PCR Primer HT (i5, TruSeq HT D501–D508) and 5′ PCR Primer HT (i7, D701–D712) install P5, i5, the Read 1 site, the Read 2 site, i7 and P7, that Read 1 is antisense to the RNA and that the first three Read 2 bases come from the SMART adapter. The page draws the standard TruSeq HT adapter bodies from `lib/illumina.py` (inferred; 2026-12-20 standard-vendor-chemistry rule) with the study's 8-base indexes as unreported windows, and P5/P7 as the universal PCR2 primers. The random primer and SMART adapter bodies are undisclosed vendor components, so the PCR1 contact bases stay undrawn; the three SMART-derived bases are drawn as the CCC copy of the reference GGG switching junction. Index-read acquisition is not reported.

## Published supplement and paired readout

The published supporting figures distinguish the native enrichment and its separate controls. Fig. S8 follows human brain RNA through fragmentation and pulldown. Figs. S9–S11 examine selected transcripts with targeted RT-PCR and Sanger sequencing. The paired NGS readout uses Pico v2 reference orientation. Read 1 is antisense to the input RNA, and Read 2 follows the input orientation after its three adapter-derived leading bases are trimmed. Both sample-index sequences and exact primer contacts remain open. [Published Supporting Figures](https://doi.org/10.1021/jacs.9b13406.s002) · [Pico v2 kit guide](https://hpap.pmacs.upenn.edu/assets/workflow/Islet%20Molecular%20Phenotyping%20Studies/Total%20RNA-Seq%20Kit%20v2.pdf)
