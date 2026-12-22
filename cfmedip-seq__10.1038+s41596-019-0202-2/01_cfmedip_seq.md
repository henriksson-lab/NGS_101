# cfMeDIP-seq — research notes

Authoritative protocol: Shen *et al.*, [10.1038/s41596-019-0202-2](https://doi.org/10.1038/s41596-019-0202-2).

## Sources read (bounded passes 2026-10-17)

- Defining article full text: earlier passes found it paywalled (routes tried: get_sources manual row, PMC ID converter, Europe PMC, OpenAlex, Semantic Scholar, nature.com preview, web search). The article PDF is now in the source bundle (`s41596-019-0202-2.pdf.txt`, Nature Protocols 14:2749–2780). A first pass read it only for adapter and PCR-primer identity. A second capped pass (2026-10-17, package pkg6) read the Procedure for spike-ins, filler, adaptor cleavage, denaturation, PCR cycles and sequencing (locators below). A third capped pass (2026-10-17, round deferred-followup-03) read Steps 46–158 (MeDIP, input-control split, washes, IPure elution, QC1/QC2 qPCR, PCR, AMPure cleanup, dual size selection, Bioanalyzer, sequencing). Steps 1–21 (filler PCR and M.SssI methylation details) remain uncurated.
- 🟢 Article PDF, 'Library preparation of cfDNA' (lines 365–367), Materials (lines 747–758) and Procedure Steps 28 (line 1443), 124 (lines 2101–2125) and 129 (lines 2188–2199): the adaptor and index primers are from the NEBNext Multiplex Oligos for Illumina (Index Primers Set 1, NEB E7335L, or equivalent). Libraries are made with the Kapa Hyper Prep Kit. Library amplification uses KAPA HiFi HotStart ReadyMix with the NEB universal primer and one unique NEB index primer per sample. The article does not print any of these adaptor or primer sequences. Step 28 allows any non-methylated adaptors.
- 🟢 Published abstract (`s41596-019-0202-2_nature_landing.html.txt` line 589): cfMeDIP-seq extends a previously published MeDIP-seq protocol; low input (1–10 ng) is enabled by adding 'filler DNA' before immunoprecipitation; libraries take ~3–4 d.
- 🟢 Published Fig. 2 legend (`s41596-019-0202-2_nature_fig2.html.txt` line 356): DNA sources are filler DNA, spiked-in *A. thaliana* DNA, cfDNA and sequencing adaptors; filler generation is Steps 1–21, cfDNA extraction Steps 22–23, and library preparation, immunoprecipitation and amplification are Steps 24–156.
- 🟢 Published Fig. 5 legend (`s41596-019-0202-2_nature_fig5.html.txt` line 356): λ filler DNA is made as PCR amplicons, in unmethylated and methylated forms tested by HpyCH4IV digestion.
- 🟢 Published Reporting Summary (`41596_2019_202_MOESM1_ESM.pdf.txt` lines 131–141, 'Antibodies used'): 5-mC monoclonal antibody 33D3 (Cat# C15200081) from the Diagenode MagMeDIP kit, diluted 1/15 to 0.16 µg per reaction, lot RD001. Lines 1–60 (software): Trim Galore, Bowtie2/BWA, MEDIPS.
- 🟢 Article PDF, second pass (`s41596-019-0202-2.pdf.txt`): introduction lines 118–135 (filler is "a mixture of in vitro–methylated and unmethylated lambda (λ) PCR amplicons"; end repair, A-tailing and adaptor ligation in a single tube; SPRI clean-ups); 'Filler DNA generation' lines 332–345 (six λ amplicons 1CpG, 5CpG, 10CpG, 15CpG, 20LCpG methylated in vitro and 20SCpG unmethylated, 50:50; filler "is not incorporated into the library (i.e., no sequencing adaptors are ligated to it)"); Table 1 lines 706–731 (forward and reverse λ filler primers, printed; not transcribed here because filler yields no reads); Materials lines 683, 694 (λ DNA SD0011, M.SssI EM0821); 'QC of cfMeDIP-seq' lines 517–540 (0.3 ng each methylated and unmethylated *A. thaliana* spike-in right before IP; <1 % and >20 % recovery targets; final PCR expected <15 cycles); 'Sequencing' lines 542–556 (HiSeq and NextSeq, single-end or paired-end 50–125-bp reads, ≥30–35 million reads per sample; paired-end preferred when fragment size is needed); Step 26 line 1377 (Kapa Hyper end repair and A-tailing); Steps 28–29 lines 1443–1472 (NEBNext adaptor, any non-methylated adaptor allowed, Kapa Hyper ligation); Step 42 lines 1527–1539 (USER enzyme cleavage of the NEBNext adaptor, 37 °C 15 min, "to ensure proper separation of the DNA strand under denaturation conditions"); Step 45 lines 1540–1542 (filler added to 100 ng total); Step 48 lines 1622–1645 (1.5 µL each 0.2 ng/µL spike-in, MagBuffer A/B; spike-ins supplied in the MagMeDIP Kit); Steps 51–54 lines 1662–1705 (95 °C 10 min, snap-cool in ice-water slush); Steps 129–131 lines 2188–2245 (KAPA HiFi, NEB universal + unique index primer; 95 °C 3 min, then the qPCR-determined cycle number, "≤10–16", of 98 °C 20 s / 65 °C 15 s / 72 °C 30 s; 72 °C 1 min). `tools/scrape_primers.py` on the article finds only the Table 1 λ primers (lines 724, 731).
- 🟢 Article PDF, third pass (`s41596-019-0202-2.pdf.txt`): Steps 46–48 lines 1602–1648 (bead wash buffer = MagBuffer A 1:4; MeDIP mix 57 µL DNA + 1.5 µL each spike-in + 24 µL MagBuffer A + 6 µL MagBuffer B); Steps 61–64 lines 1735–1754 (7.9 µL, 10 %, of the denatured sample is the input control, IC; 79 µL is the IP sample); Steps 65–71 lines 1755–1840 (antibody diluted 1:15 in water; 2.4 µL diluted antibody + 0.6 µL MagBuffer A + 2 µL MagBuffer C per IP; 20 µL washed Magbeads; 4 °C, 17 h, 10 r.p.m.); Steps 73–97 lines 1848–1966 (3× MagWash Buffer-1, 1× MagWash Buffer-2 on an ice-cold magnet; two 50-µL IP-EB elutions from the IPure Kit v2 at room temperature; IC topped to 100 µL); Steps 98–116 lines 1967–2019 (carrier, isopropanol and IPure beads, wash buffers 1 and 2, buffer C elution 25 + 23 µL, topped to 50 µL; eluate is single-stranded until PCR); Steps 117–123 lines 2020–2100 (QC1: MagMeDIP-kit *A. thaliana* primer pairs, sequences not printed, KAPA SYBR Fast; recovery and specificity formulae from Taiwo et al.); Steps 124–128 lines 2101–2180 (QC2 qPCR with SYBR Green and pooled NEB index primers; IC–IP Ct difference 3–5; ≤15 cycles for IP); Steps 129–131 lines 2188–2258 (110 µL PCR split into 2 × 55 µL); Steps 132–143 lines 2259–2297 (pool, 1× AMPure XP, 2× 80 % ethanol, 100 µL low TE); Steps 144–156 lines 2318–2363 (0.6× AMPure, keep supernatant and discard beads with large fragments; 1.2× AMPure on the supernatant; elute 20 µL low TE); Step 157 line 2368 (Bioanalyzer, 1–2 ng/µL, 20–40 ng); Step 158 lines 2390–2396 (IP samples sequenced paired-end 75 bp, ≥30 million reads; IC samples optional); Step 160 line 2411 (adaptor trimming; UMI adaptors optional).
- Not evidence for this protocol: the Butcher and Beck Nano-MeDIP-seq author draft on disk is a distinct related method; its adapter oligos (scraper hits lines 1010–1123) are not transferred.
- Not evidence for this protocol (labelled lead only): OICR Genome Research Platform cfMeDIP SOP v2.5 (`OICR_cfMeDIP-SOP-v2.5.pdf.txt`, read lines 1–60, 128–186, 327–461, 868–1050). It is a later institutional service SOP that does not cite the 2019 article; it uses KAPA Hyper Prep, IDT xGen Duplex Seq adapters with a dual 3-bp UMI and xGen Duplex primers, methylated/unmethylated *A. thaliana* spike-ins and 90 ng methylated λ filler. Its reagent choices cannot establish the 2019 protocol's adapter or primers and are not transferred.

## Evidence used

- 🟢 λ filler DNA is added before immunoprecipitation to permit 1–10-ng inputs (abstract); spiked-in *A. thaliana* DNA is part of the workflow (Fig. 2 legend).
- 🟢 Library preparation precedes immunoprecipitation, which precedes amplification (Fig. 2 legend, Steps 24–156).
- 🟢 Kapa Hyper end repair and A-tailing (Step 26), NEBNext adaptor ligation (Steps 28–29), USER cleavage of the adaptor (Step 42), λ filler to 100 ng (Step 45), 0.3 ng each of methylated and unmethylated *A. thaliana* spike-in (Step 48), heat denaturation at 95 °C for 10 min with snap-cooling (Steps 51–54), MeDIP, then indexing PCR with a per-sample, qPCR-determined cycle number (Steps 124–131). The graph follows this order.
- 🟢 After denaturation 10 % is set aside as the input control (IC). The IP sample is captured with the 5-mC antibody and Magbeads, washed, eluted with IP-EB and purified with the IPure Kit v2. The IC is purified side by side and serves as the qPCR reference (Steps 62–128). Step 158 says IC libraries can also be sequenced; the graph records the IC as a QC terminal and does not draw a separate IC library.
- 🟢 After PCR, the library gets a 1× AMPure cleanup and a 0.6×/1.2× AMPure dual size selection (Steps 132–156). The graph draws both with their discarded fractions.
- 🟢 Filler DNA is not adapter-ligated, so it does not contribute reads (lines 342–345).
- 🟢 Sequencing: the Procedure (Step 158) specifies paired-end 75-bp reads with at least 30 million reads per IP sample; the 'Sequencing' section (lines 542–556) reports single-end or paired-end 50–125-bp reads on HiSeq/NextSeq for the authors' runs. The two passages describe a recommendation and a range, not a conflict. The model does not assign index-read acquisition.

## Named E7335L adapter and 20SCpG filler

The [NEB E7335L manual v8.0_6/24](https://www.neb.com/-/media/nebus/files/manuals/manuale7335.pdf?rev=4bf1622b342b4d73a2b01443068ed2c5)
identifies adaptor E7337AA in the kit-components table and gives its
5′ phosphate, internal dU, and phosphorothioate bond preceding the terminal
dT in “NEBNext Adaptor for Illumina Overview” and the Set 1 primer table.
The model selects that named non-methylated adapter option from Procedure
Steps 28–29. It pairs the vendor dT with the cfDNA dA and follows the same
hairpin through Step 42 USER cleavage and the opened arms into the
denatured cfDNA. The paper permits equivalents and does not specify a
study lot or manual revision.

The same NEB Set 1 table identifies the universal primer sequence and
indexed-primer family. 🟡 Since the 2026-12-20 prose round the model draws
the NEBNext Index 1 Primer (manual p. 4: `CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC-s-T`,
expected index read `ATCACG`) as the representative Set 1 member, marked
inferred, because the article does not report which index each sample
received. The readout declares the standard TruSeq Read 1, Index 1 and
Read 2 primers (inferred from the NEBNext primer ends); Read 1 and Read 2
are the Step 158 PE75 reads and the index read stays a candidate because
the article does not report it. The
vendor revision history records a January 2018 correction to the printed
adapter sequence. The selected sequence here comes from the cited
edition. The earlier product revision and original study lot remain
open.

The defining article’s Table 1 prints the PCR pair for the short,
unmethylated 20SCpG filler. Steps 2, 8, 20 and 21 use PCR-derived filler,
retain this fragment unmethylated, and pool it with five methylated
amplicons before Step 45. Its known sequence ends are displayed inside
the representative filler duplex. It is an independent population with
no library adapters. The internal λ sequence and the five methylated
amplicons stay regional in the schematic. No public reads were sampled.

[Taiwo et al. 2012, reference 16](https://www.researchgate.net/publication/221688580_Methylome_analysis_using_MeDIP-seq_with_low_DNA_concentrations)
prints the same 20SCpG primer pair in Table 2. That table reports 403 bp and
lists reference coordinates 44,589–44,863, spanning 275 bases inclusive.
Shen 2019 Table 1 reports 274 bp. The schematic uses Shen’s preparation and
shows both published primer-derived ends with a symbolic internal span.
Taiwo’s Box 4 supplies the QC1 calculation provenance. Taiwo’s Table 2 and
Procedure Step 33 describe its own paired-end adapters and PCR primers;
the selected 2019 library uses the E7335L chemistry described above.

## Protocol boundary

cfMeDIP-seq is an enrichment assay and does not infer single-base methylation as bisulfite or enzymatic-conversion libraries do.

## Open questions

- The paper leaves exact kit revision, any substituted adapter stock, per-sample index, and the first-copy geometry open. QC2 sets the PCR cycle count per sample (Steps 124–131).
- Diagenode MagMeDIP kit manual (antibody/IP buffer conditions, kit spike-in controls): deferred vendor original.
- QC1 primer pairs for the *A. thaliana* spike-ins are kit-supplied and not printed (Step 117).
- Spike-in *A. thaliana* DNA sequences: supplied in the Diagenode MagMeDIP Kit / DNA methylation control package, not printed in the article. The other five Table 1 λ filler primer pairs and upstream filler production are summarized in the paper. The schematic models one representative filler product at pooling.
- Shen et al. 2018 Nature (10.1038/s41586-018-0703-0) predecessor Methods: deferred; predecessor values would not establish the 2019 protocol's choices.


## Critical re-review, 2026-10-17

Removed the invented discarded complementary strand. Denatured strands of both polarities remain in the population supplied to the input-control/IP split.

Inspected scope: Local denaturation, input-control and IP branch declarations; no new reaction-source assertion. This bounded correction does not complete the linked-source or two-reader absence audit.

## Native ownership migration, 2026-10-18

Sources read: s41596-019-0202-2.pdf.txt: original 2019 defining article, Procedure28–45 (ligation,0.8× cleanup,USER37°C15min,MinElute),48–55 (spike-ins/denaturation),62–86 (IP/input split),87–131 (IPure single-strand eluate,QC1/QC2,44µL production PCR),132–158 (cleanups/paired75 sequencing); original identity from manifest and printed DOI.

Removed protocol_specs.get/Definition/workflow and rna_library_operations.molecule. Protocol owns NEBNext-specific endpoint roles instead of generic TruSeq dual-index defaults, independent cfDNA/filler/control populations and both denatured polarities. Actual single-stranded IP eluate is retained through six1µL analytical qPCR aliquots into44µL production PCR. Source0.8× post-ligation and MinElute post-USER cleanup added in source order; adapter geometry remains unavailable. Non-amplified filler/control material is unresolved rather than physically discarded. Step158 PE75 selected explicitly; broader SE/PE50–125 variants retained in notice.

Model boundaries: Kit revision and physical adaptor/primer sequences/sites; native first-copy PCR proof; exact recovery of non-library co-IP material; linked predecessor/vendor originals not re-read. No source-absence claim is accepted by this capped pass. Bundle oligo scraper run and source passages checked.


🟡 The production graph follows the 44 µL IP eluate into the prepared reaction, through two separate PCR tubes, and into the pool before bead purification. Both primer geometry references retain the single-stranded IP mixture. Filler and other nonlibrary material can carry through the PCR pool into cleanup. Exact primer pairing and component recovery remain open. (Procedure Steps 129–134.)

## Physical handoff in dual size selection

The published Procedure, steps 144–156, transfers the first
AMPure supernatant to a fresh tube and discards the original beads.
The second bead addition is 120 µL relative to the original 100 µL
input. The graph follows the second bead-bound fraction through
washing and low-TE elution, with separate fates for material
excluded in the first bead fraction, second supernatant and washes.

### Checkpoint 4060 source follow-up

The published Procedure step 157 takes a Bioanalyzer High Sensitivity DNA aliquot after the final low-TE elution. The retained library then enters paired-end sequencing in step 158. Optional Qubit quantification and a separate sequenced input-control library remain outside this selected IP handoff. [Published Procedure](https://www.nature.com/articles/s41596-019-0202-2)
