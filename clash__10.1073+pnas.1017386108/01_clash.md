# CLASH

Defining original: https://doi.org/10.1073/pnas.1017386108

Kudla et al.(2011), *Cross-linking, ligation, and sequencing of hybrids reveals RNA–RNA interactions in yeast*.

## Originals read (current, 2026-12-22)

🟢 Published article `pnas.1017386108_PMC3116431.html.txt`: abstract1121, rationale1127–1129, Fig1 caption1137, Results1142–1151 and Methods1218–1220.

🟢 Published CLASH SI (`user_pnas.201017386si.pdf`, user browser download 2026-12-22, MANIFEST "moredocs6"), read in full: SI Materials and Methods (Plasmids and Strains; Cross-Linking, Library Preparation, and Sequencing; Reference Sequences; Bioinformatic Analyses; 3′ Mapping of Truncated U2), Figs. S1–S7 legends, Table S1.

🟢 Dataset S1 (`user_clash_sd01.xls`): scoring table of the 253 snoRNA–rRNA clusters and chimera listings. It contains no oligos. The snR55 cluster supports the Figure 2A example used on the page.

🟢 Cited CRAC SI (`user_crac_0901997106si.pdf`, also in this directory). The CLASH SI names it as "the detailed protocol in the supporting information for the article by Granneman et al.". Read in full; see `crac__10.1073+pnas.0901997106/01_crac.md`.

`tools/scrape_primers.py` was run on the directory; the Solexa oligo hits were verified in the SI text.

## Library oligonucleotides (CLASH SI, verbatim)

- Solexa 5′: 5′-/InvddT/GTTCAGAGUUCUACAGUCCGACGAUC-3′ (IDT)
- Solexa 3′: 5′-rAppTCGTATGCCGTCTTCTGCTTGT/ddC/-3′ (IDT)
- Solexa RT oligo: 5′-CAAGCAGAAGACGGCATAC-3′
- Solexa PCR Forw: 5′-AATGATACTGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA-3′
- Solexa PCR Rev: 5′-CAAGCAGAAGACGGCATACGA-3′

These are identical to the Solexa entries of CRAC Table S5. The CLASH SI does not mark the RNA part of the 5′ linker. The model takes the boundary GTT | CAGAG… from the italics in CRAC Table S5, the detailed protocol the CLASH SI cites. The two papers come from the same laboratory, and the CLASH Nop1/Nop56/Nop58 data are the 2009 CRAC datasets. The oligos are defined locally in `tools/clash.py` from the CLASH SI; no CRAC constructor is imported. The interlock is computed there, and the module raises if it fails: RT primer = reverse complement of 3′ linker bases 3–21; PCR Rev = reverse complement of bases 1–21; the 3′ 21 bases of PCR Forw equal the 5′ linker read as DNA.

The miRCat33 linker in the SI belongs only to the separate total-RNA U2 3′-end mapping assay (TA cloning), not to the CLASH library.

## Chemistry and model

🟢 HTP-tagged Nop1/Nop56/Nop58 yeast, in vivo UV, IgG Sepharose, TEV, RNace-IT 1 U for 5 min at 37 °C (CLASH SI), 6 M guanidine and nickel. On-bead TSAP, 3′ linker ligation (no ATP, 25 °C), PNK/[γ-32P]ATP and 5′ linker ligation (1 mM ATP, 16 °C) follow the cited CRAC SI. Then imidazole elution, TCA, NuPAGE/nitrocellulose selection, proteinase K, RT with the Solexa RT oligo, PCR with Solexa PCR Forw/Rev and gel purification. Sequencing was single-end 50 nt on the Illumina–Solexa platform. The CLASH SI says: "Because linker ligation reactions were performed at either 16 °C or 25 °C, RNA stem structures were apparently largely preserved, allowing formation of chimeras."

🟡 Timing of the RNA–RNA join: RNase A/T1 leaves 5′ hydroxyls, and T4 RNA ligase needs a 5′-phosphate donor. The 3′ linker reaction contains no ATP, so only the preadenylated linker can be joined there. The page therefore places the arm-to-arm join in the ATP-containing 5′ linker reaction, after PNK. This is an end-chemistry inference, labelled INFERRED on the page. Neither SI states which reaction formed the chimeras.

🟡 Read 1 primer: Illumina Small RNA Sequencing Primer, inferred standard vendor chemistry (2026-12-20 rule). It ends at the copied 5′ linker, so Read 1 starts at the 5′ arm of the chimera.

Representative molecule: the RDN18–snR55 chimera of Figure 2A. The printed paired intervals are RDN18 1266–1277 and snR55 80–91, with a G–U wobble. The flanks are placeholders. The two arms are drawn paired until they are joined.

## Published discrepancies

- UV dose for the same Nop1/Nop56/Nop58 experiments: CLASH SI "1.6 mJ/cm2"; CRAC SI "1.6 J/cm2". Neither source resolves it, and the model does not compute with it. Declared as a `SourceDiscrepancy` on the crosslinking step.
- Solexa PCR Forw position 9 is T, whereas the Illumina P5 / small RNA PCR primer 1 has G. Both supplements print the same sequence. Declared on `pcr_fwd`, as on the CRAC page.

## Linked sources and disposition

- CRAC 2009 main article and SI: read (procedural delegate).
- Granneman CRAC SI references (Pak and Fire 2007; Ule 2003) cover Sanger-route oligos only and are not relevant here.
- Brr2-HTP variant (culture-medium irradiation, polysome spins): described in the SI and not drawn separately; it uses the same library chemistry.
- SuperScript III and Illumina procedures: standard vendor chemistry.

No missing-information claim is made. No public reads were sampled.

## History (superseded passes)

The sections below record earlier capped passes made while both supplements were unavailable. Their open items are resolved by the SI reading above.

### Earlier originals-read record

🟢 Published article `pnas.1017386108_PMC3116431.html.txt`: abstract1121, rationale1127–1129, Fig1 caption1137, Results1142–1151 and Methods1218–1220. Article identity/title and exact SI/predecessor links checked. Original SI PDF and datasetXLS remain gated; the failed EuropePMC XML route does not make the article unavailable because its published PMC HTML is readable. Mandatory full-bundle scraper run after resumed retrieval: one non-library Northern-probe hit, checked against its source context and not used as a library primer. Preliminary2026-10-28 reading is history, not an independent second pass.

## Actual strategy and model

🟢 HTP-tagged yeast RNPs were UV-crosslinked, captured with IgG, TEV-cleaved, denatured with6Mguanidine and immobilized on nickel resin. The article explicitly reports that noncovalent protein interactions are disrupted while RNA duplexes appear stable. Linker-ligation reactions16°C or25°C allow hybrid formation. Results describe directly joined RNA arms, not an inserted bridging adapter; the remaining outer ends accept library linkers. Source high-throughput readout is Illumina–Solexa50nt. This pass does not establish exact historical adapters, ligase/end preparation, PCR or primer geometry from that summary.

🟡 The graph starts with the UV-crosslinked yeast extract and follows IgG capture, TEV release and denaturing nickel capture into the conditional hybrid-forming reaction. Protein, unjoined RNA and alternative ligations are not silently removed. Ligase/buffer/end details from the inaccessible SI and unreviewed CRAC predecessor remain explicit source items. The local selected-event constructor can join two explicit RNA arms only when the caller supplies compatible5′phosphate/3′OH; it does not assert those states were prepared by an uninspected source step. Joining preserves every RNA nucleotide and consumes the selected end groups. It predicts neither cellular interaction truth nor ligation yield/folding stability. The ligation view shows two schematic RNA arms from the prepared complex, then the selected direct junction on a separate product. The presentation leaves the pairing register and physical end groups open.

No base-pair drawing is invented for unknown study arms. No RT template-switching recipe is substituted for RNA ligation. Biological duplex assignment requires the original crosslink/capture evidence and computational/experimental controls; an observed chimera alone is not proof of a unique in-vivo interaction.

## Sources deferred and ancestry

🟢 Main Methods explicitly says CRAC on Nop1/Nop56/Nop58 was described previously, ref2 DOI10.1073/pnas.0901997106, *Identification of protein binding sites on U3 snoRNA and pre-rRNA by UV cross-linking and high-throughput analysis of cDNAs*. This supports an explicit component-lineage candidate for purification/library strategy, limited by the unread predecessor and inaccessible SI. No predecessor constructors are imported. The2013 Argonaute/miRNA CLASH application is not treated as this original yeast library recipe.

Actual blocked SI: https://pmc.ncbi.nlm.nih.gov/articles/instance/3116431/bin/1017386108_pnas.201017386SI.pdf ; dataset https://pmc.ncbi.nlm.nih.gov/articles/instance/3116431/bin/1017386108_sd01.xls . Relevant SI index also gated. Notes status, source-qualified prefix only; no missing-information conclusion or finished output.

## Bounded publication review, 30 October 2026

The published PMC HTML original was re-read at1121–1153 and1215–1226: rationale, Fig1/Results, capture/library summary and direct predecessor/SI referrals. Mandatory bundle oligo scraping was repeated. This is one original, not an independent linked-source absence review. RNA arm joining, library linker addition and cDNA sequencing are distinct operations; the source's Illumina–Solexa50nt readout does not identify exact historical ligase/end/adapter/RT/PCR inputs.

Required `unreviewed_chemistry` remains, together with two unreviewed ligation-input inventory gaps and no sequencing terminal. The one-step graph begins with a prepared nickel-bound complex and does not reconstruct the source's capture-to-library producer. Main Methods explicitly delegates to the real CRAC predecessor (10.1073/pnas.0901997106) and SI Methods. Existing manifest download-gate rows identify the actual SI PDF/dataXLS/index; none was retried in this pass and no universal inaccessibility or source-absence conclusion follows.

The source's HTP/IgG–TEV/guanidine/Ni capture and16°C/25°C ligation summary cannot assign uninspected prepared end chemistry or library polymers. A selected compatible-end joining helper is not evidence that those ends were prepared experimentally. Protein/unjoined RNA and alternative products remain material until source-qualified separation. Direct RNA ligation is not replaced with an RT template-switching recipe or a later Argonaute/miRNA CLASH protocol. The current source/model hold remains explicit and the private graph unpromoted.

## Cited CRAC method follow-up

The cited [2009 CRAC original](https://pmc.ncbi.nlm.nih.gov/articles/PMC2688437/)
was checked at Figure 1C and Results sections on the Rrp9 and deep-sequencing
branches. Figure 1C and the Rrp9 description distinguish RNA end preparation,
ligation of the activated 3′ linker, 5′ phosphorylation, 5′ linker ligation
and cDNA synthesis. The deep-sequencing section explicitly changes the linkers
to Solexa-compatible versions. The Rrp9 cloning linkers therefore cannot
establish the exact oligos for the CLASH sequencing workflow. The CRAC
sequencing supplement and the CLASH Supplemental Methods are still needed to
check which library steps and linker variants the latter used. No public reads
were sampled.

## Outer linker and cDNA handoff

The defining Results lines 1129–1142 describe direct RNA–RNA joining, attachment of the two outer library linkers, and amplification of hybrid-derived cDNA for 50-nt Illumina–Solexa sequencing. The graph now draws the outer linker contributions on the selected RNA product and carries this class into an explicit cDNA-library handoff. The source leaves the timing of individual outer and inner joining events and the full physical workup unresolved.

The CLASH supplementary PDF still returned a browser challenge on PMC, and the publisher supplement route could not be opened in this pass. The cited 2009 CRAC main article identifies different linkers for Solexa sequencing versus cloning. Its sequencing supplement remains necessary for exact precursor and linker assignments. The observed hybrid class does not assign source adapter polymers. No public sequencing reads were examined before that review could be closed.

## First-strand and amplification boundary

The defining Results and Methods describe cDNA generation and amplification
after the outer oligonucleotides are joined. The cited Granneman 2009 article,
Figure 1C and Results on the Rrp9 and deep-sequencing branches, establishes the
RT/PCR handoff and identifies a separate Solexa linker design. The private
diagram follows a representative first strand if RT spans the RNA junction.
It places the copy of the RNA's 3′ arm before the copy of the RNA's 5′ arm in
the first strand's 5′→3′ orientation. The subsequent PCR takes that cDNA
contribution and records both unresolved primer roles. The diagram leaves
RNA release and carryover, exact linker and primer orders, and primer
contacts open. [Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC3116431/)
[Cited CRAC article](https://pmc.ncbi.nlm.nih.gov/articles/PMC2688437/)

The exact CLASH supplementary PDF still returned a browser challenge on PMC.
The cited CRAC SI PDF has a recorded HTTP 404 in its source manifest and
remains unread. Both are needed to check the preparation in detail. No public
reads were sampled.

## Conditional RNA-arm topology

The snR55–18S example in Fig. 2A distinguishes the paired guide–target
region from flanking RNA at the candidate internal ligation site. The
Results describe a loop spanning the join as a proposed explanation for
the flanks observed between paired intervals. The model now shows one
possible precursor arrangement with the guide-side 3′ flank and target-side
5′ flank at the same end of the duplex. The joined RNA remains the separate
product. Placeholder widths are schematic, and the sample's actual pairing
register, termini and outer linker chemistry remain open.
[Kudla et al., Results and Fig. 2A](https://pmc.ncbi.nlm.nih.gov/articles/PMC3116431/)

```
{{scene: clash.paired_arm_reference()}}
```


## Outer linker evidence for the hybrid library

The CLASH Results and Figure 1A identify two remaining outer RNA ends
available for linker ligation. The workflow now shows the two separate
linker views alongside the prepared RNA arms. The cited Granneman CRAC
Figure 1C illustrates 3′ dephosphorylation followed by an adenylated
linker, and its deep-sequencing subsection specifies a change to
Solexa-compatible linkers. In the CLASH paper, the named miRCat33 adapter
appears in a separate total-RNA U2 end-mapping assay with a U2-specific
PCR. That assay does not identify the linkers of the selected hybrid
library. The exact CLASH outer strands, activation states and ligation
order remain open. No reads were sampled.
[Defining CLASH Results and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3116431/)
[Cited CRAC, Figure 1C and deep sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC2688437/)

### Checkpoint 4040 source follow-up

The cited CRAC Figure 1C and Discussion show proteinase K release before RNA copying, with possible crosslink-derived residue on the template. The selected yeast CLASH graph uses that precedent conditionally between linker-bearing RNA and RT. The precise CLASH release substrate and conditions remain open. The CLASH SI locator returned a PMC verification page and the official PMC Cloud listing contained no files. [Cited CRAC, Figure 1C and Discussion](https://www.pure.ed.ac.uk/ws/portalfiles/portal/7570014/PNAS_2009_Granneman.pdf) [CLASH SI](https://pmc.ncbi.nlm.nih.gov/articles/instance/3116431/bin/1017386108_pnas.201017386SI.pdf)


## Selected readout evidence

The published Chimeric Reads in CLASH Data and Bioinformatics Analyses sections assign the 50-nt Solexa reads to an analysis that separately maps the two intervals in a selected chimeric cDNA. Neither section establishes an instrument mate layout for that historical preparation. The complete CLASH and delegated CRAC supplements remain open. [Published CLASH article](https://pmc.ncbi.nlm.nih.gov/articles/PMC3116431/)

The selected yeast view follows the joined RNA through the inferred CRAC proteinase release and complementary DNA copy. Both RNA-derived intervals remain in the final duplex. Unknown flanks and outer linker contributions use paired placeholders to indicate local geometry without assigning their bases or lengths. The 50-base readout can support two alignment hits on the same cDNA. [Published Figure 2A and Bioinformatic Analyses](https://pmc.ncbi.nlm.nih.gov/articles/PMC3116431/) [Cited CRAC precursor](https://pmc.ncbi.nlm.nih.gov/articles/PMC2688437/)
