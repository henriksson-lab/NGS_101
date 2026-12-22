# Gel-seq: whole-genome and transcriptome sequencing by simultaneous low-input DNA and RNA library preparation using semi-permeable hydrogel barriers

Defining DOI: https://doi.org/10.1039/c7lc00430c

## Published original and scope

🟢 Hoople et al., Lab on a Chip17:2619–2630(2017), DOI10.1039/c7lc00430c. The institutional PDF begins with an eScholarship cover sheet, followed by the publisher-typeset article carrying this DOI, journal pagination and22June2017publication date. This is the published original, not the later2018JoVE protocol. Read Experimental overview and Gel-seq protocol onpp2620–2624; discussion confirms that genomic MDA was tested but not required in the chosen route. The publisher HTML returned403 to the standard fetcher; its abstract was identity-screened via web. Publisher-linked supporting information returned404. The institutionally hosted article remains available despite those failures.

Mandatory oligo scraper was rerun after the institutional PDF became available. The one relevant primer hit was verified in the article. This is a low-input100–1000cell method, not a single-cell barcode protocol or an inferred G&T-seq recipe.

## Actual separation substrate

🟢 Intact cells enter diluted SMART-Seqv4 lysis buffer. Source adds3′SMART-SeqCDSPrimerII plus a random hexamer with SMART handle: `AAGCAGTGGTATCAACGCAGAGTACNNNNNN`. This N6 is a random priming domain, not an asserted UMI. Lyse72°C3min, then SMARTScribe/template-switch reaction42°C90min and70°C10min inactivation. Genomic DNA remains in the same sample. The separation substrates are genomicDNA and RNA/cDNA hybrids: reverse transcription occurs BEFORE separation, not after isolating nativeRNA.

🟢 In the polyacrylamide device, the low-density4%T/3%C layer stops genomicDNA while permitting smaller transcript-derived material to pass; the30%T/5%C layer retains RNA/cDNA hybrids. Apply210V30min, then excise spatially distinct gel regions. The local GelFraction objects encode source-declared populations and positions only; they do not calculate pore size, perfect partition, migration velocity or losses.

## Physically independent branches

🟢 Each gel region enters a separate tube. Crush/soak with40µl water for genomic material or80µl for RNA/cDNA,37°C8–12h. An8µm mesh filter at2600RCF5min removes gel fragments. Only the genomic fraction receives Qiagen protease50°C15min followed by70°C15min. Protein digestion is not a physical purification; nonvolatile reaction products persist during the subsequent vacufuge concentration to5µl. The RNA/cDNA sample is concentrated separately to10µl. Evaporated water is explicit waste; sample concentration does not erase protein/RNA contaminants.

🟢 The transcript fraction undergoes20–30cycle qPCR using one source PCRPrimerIIA species with KAPASYBRFast, choosing cycles from the qPCRcurve, then AMPure cleanup under the historical SMART-Seq manual. Its unknown inward primer sites are explicitly unavailable; symmetry is declared only because the source specifies one species, not because a pool is silently treated as one primer.

🟢 Both branches subsequently use Nextera XT. The study specifies half volume for purified cDNA and reports it as an option for gDNA. These remain unassembled terminal handoffs; no kit adapter topology, selected indices or run schedule are invented. The graph has no finished library or acquired read output.

## Deferrals and lineage

Publisher supporting information, exact historical SMART-Seqv4 oligos/manual and NexteraXT instructions remain follow-up originals. Full step-level kit workup and final strands/read layouts are unassembled, not confirmed absent. Device fabrication materials are source-described but not a computed polymer model. The article explicitly attributes modified Smart-Seq to Ramsköld and cites NexteraXT; these support component-level lineage suggestions only, without copying an unspecified or current kit revision.

## Completion

Bounded original-source pass only. Catalogue remains notes. Private partial graphs retain explicit uncovered source inventory and unresolved terminal handoffs; passing structural/local checks does not complete source review. No two-reader missing-information pass has been performed.

## Bounded publication follow-up (2026-10-30)

The published institutional article's Experimental section sends both recovered branches to separate Nextera XT preparations (text492–504). The current model stops at concentrated genomic DNA and amplified/purified cDNA, before those library-producing preparations. The required `unassembled_source` item therefore remains uncovered; a downstream sequencing label alone cannot complete the model. The cited originals are Illumina Nextera XT DNA Library Preparation Guide Part15031942 Rev.E (2015), reference13/text987–988, and Clontech SMART-Seqv4 Ultra Low Input RNA Kit User Manual (2016), reference14/text989–990. Their applicable detailed chemistry remains unreviewed; current guides are not substitutes.

A future bounded implementation should preserve actual SMART and KAPA supply components, independent genomic/cDNA library paths, QC and loading stocks without inventing occupied polymers or kit formulations. This pass reread published text418–438,477–504,987–990 and ran the mandatory existing-bundle scraper. One original; no acquisition, model changes or builds. Notes status remains a model-scope hold with real source dependencies, not an absence finding.


## Publication readiness

The private preview now follows both gel fractions through independent Nextera XT library preparations and sequencing allocations. The reverse-transcription step shows the source's random-primed subpopulation with its SMART handle and variable copied transcript. The separate CDS primer and template-switch reagent are still present. The cDNA amplification consumes one prepared KAPA SYBR Fast mix, with its polymerase, nucleotides, dye and buffer tracked as constituents. The 2016 SMART-Seq v4 manual supports the named AMPure purification step. Its generic sequencing and validation options do not set Gel-seq's exact allocations. [SMART-Seq v4 manual, 012516](https://bpb-us-e1.wpmucdn.com/websites.uta.edu/dist/4/4833/files/2023/10/SMART-Seq_v4-Ultra-Low-Input-RNA-Kit-for-Sequencing-User-Manual_012516.pdf)

The published supporting information was accessible through the publisher's PDF indexing route. Its sequencing section specifies MiSeq v3, loading at 27–30 pM, at least 50 cycles for Read 1 and two 8-cycle index reads. Exact Read 1 length, additional acquired read layout and selected oligo/index members are unassigned. The tube-based controls appear as separate preparations in the supplement and are not used to reconstruct the gel fractions. [Published supporting information](https://www.rsc.org/suppdata/c7/lc/c7lc00430c/c7lc00430c1.pdf)

The cited Nextera XT DNA Library Preparation Guide is available as a
mirror bearing the original January 2015 date and part number 15031942
Rev. E. Pages 8–16 establish ATM and TD tagmentation, NT neutralization,
the initial extension and 12-cycle PCR with N7XX and S5XX index primers,
and AMPure XP cleanup. Each Gel-seq fraction now follows its own copy
of these stages. The published article prescribes half volume for the
purified cDNA and reports half volume as an option for gDNA. ATM is one stock that supplies the catalyst and loaded arms.
The exact kit oligo sequences, first-cycle contacts, selected indexes
and study-specific handling after cleanup remain unassigned.
[Nextera XT Rev. E](https://manualzilla.com/doc/5986296/nextera-xt-dna-library-preparation-guide-part---support)

## Single-primer SMART amplification reference

The 2016 Clontech SMART-Seq v4 manual 012516, Figure 2 and §V.B, identifies the shared SMART sequence introduced by the CDS and template-switch reagents as the basis for PCR with one Primer II A species. A later published SMART-Seq v4 application gives an explicit custom Primer II A sequence. The companion panel checks this reference sequence on both ends of a conditional duplex copied from Gel-seq's random-primed and template-switched cDNA class. Gel-seq's actual PCR still receives the gel-recovered hybrid preparation. Its kit primer sequence, first-copy geometry and native amplification products remain open.
[Clontech SMART-Seq v4 manual](https://bpb-us-e1.wpmucdn.com/websites.uta.edu/dist/4/4833/files/2023/10/SMART-Seq_v4-Ultra-Low-Input-RNA-Kit-for-Sequencing-User-Manual_012516.pdf)
[Published custom Primer II A, long-read cDNA sequencing methods](https://doi.org/10.1371/journal.pbio.3003897)

## Initial extension in each Nextera XT preparation

Rev. E, “Amplify NTA,” adds both index primers and NPM before
the 72 °C incubation that precedes the cycling program. Each
Gel-seq branch now follows its neutralized DNA through that initial
extension and into the 12 cycles with the same reagent inventory.
The workflow leaves the occupied positions, exact extended ends
and index members open. No reads were sampled.
[Nextera XT Rev. E, pp. 12–13](https://manualzilla.com/doc/5986296/nextera-xt-dna-library-preparation-guide-part---support)

🟢 Gel-seq prepares different genomic and cDNA Nextera XT libraries from the recovered fractions. The two recovered indexed stocks feed their respective acquisition plans. Pooling, loading fractions and any untransferred remainders remain open.

Both actual Nextera XT branches now show the common mosaic-end interval from the named ATM stock. The initial extension and the subsequent cycles share the same PCR mix and oligos. The diagram does not assign individual index members or complete primer footprints. [Illumina Nextera adapter table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm).


The authors' later Gel-seq demonstration uses SMART-Seq v4 catalogue 634888 and repeats the production cDNA PCR with the kit primer. Its §3 treats the added SMART-tagged hexamer as optional. The 2017 preparation retains its reported hexamer addition. The later materials table identifies that protocol's kit without resolving the original Primer II A order or occupied first-copy sites. [2018 author protocol and materials](https://www.jove.com/t/57315/gel-seq-method-for-simultaneous-sequencing-library-preparation-dna)

### Recovered cDNA feeding Nextera XT

The defining Experimental section puts AMPure XP purification between
Primer II A amplification and transcript-library tagmentation. The
recovered view carries the copied SMART-tagged cDNA as its selected
substrate. RNA and original primers remain possible companions of the PCR
mixture, with post-cleanup recovery unresolved. The original Primer II A
order and its native initiating contact still need evidence.
[Published article, pp. 2623–2624](https://escholarship.org/content/qt4120h56x/qt4120h56x.pdf?t=pgbs82#page=5)

### Inferred Nextera XT terminal geometry

🟡 Both selected branches use the reported Nextera XT preparation. The preview shows one fragment bearing the distinct S5 and S7 adapter classes. It follows the transferred handle windows into the filled duplex, checks the inward contacts of the carried N7XX and S5XX primer families, and places the symbolic index members in the selected PCR product. The individual index sequences and recovery of other tagmentation products remain open. The SMART-Seq v4 first-copy ambiguity is upstream of this reconstruction. [Cited Nextera XT Rev. E](https://manualzilla.com/doc/5986296/nextera-xt-dna-library-preparation-guide-part---support) · [Illumina Adapter Sequences, February 2016, p. 12](https://eurofinsgenomics.eu/media/1610545/illumina-adapter-sequences.pdf#page=12)

### Custom PCR Primer II A comparison

The eLife 101918 key resources table prints an IDT order named PCR
Primer II A. Its 23 bases match the shared SMART tract used in the
copied-duplex reference. The comparison leaves the study’s Takara stock
and the initiating contact on the actual gel-recovered hybrid open.
[eLife key resources table](https://pmc.ncbi.nlm.nih.gov/articles/PMC12327943/pdf/#page=26)

## The two sequenced fractions

The version of record, Experimental section pp. 2622–2624, identifies the
first-strand buffer and RNase inhibitor in the post-lysis RT master mix.
The model records these contributions separately from SMARTScribe and the
source-named oligos. Both recovered fractions receive Nextera XT sequencing
handles and their own index pairs. The transcript route adds an earlier
SMART amplification. Its initiating Primer II A contact is still open.
The transcript library is shown at the readout, and the independent genomic
DNA library is shown with its own molecular workflow.

## PCR Primer II A and the first copy (2026-12-20)

🟢 SMART-Seq v4 manual 012516, Figure 2, states that the SMART-Seq v4
Oligonucleotide, the 3′ SMART-Seq CDS Primer II A and PCR Primer II A
share a stretch of identical sequence. §V.B says PCR Primer II A
amplifies cDNA from the SMART sequences introduced by the CDS primer and
the switch oligo. Appendix C says that the amplification primer carries a
5′ chemical block. The block itself is not identified.

🟡 The manual does not print the primer bases. The Clontech Super SMART
PCR cDNA Synthesis Kit manual PT3656-1 (PR762285, 2007), §II List of
Components, prints `5′ PCR Primer II A 5′-AAGCAGTGGTATCAACGCAGAGT-3′`.
This is the same 23-base tract that opens the Gel-seq SMART-tagged random
primer printed in the published Experimental section. Gel-seq uses the kit
primer without modification. Under the 2026-12-20 standard-vendor rule the
model therefore draws that sequence as inferred and names SMART-Seq v4 as
the kit. [Clontech PT3656-1](https://www.takara.co.kr/file/manual/pdf/PT3656-1.pdf)

🟡 The representative cDNA is random-primed. It also reaches the RNA 5′ end
and switches to the SMART-Seq v4 Oligonucleotide, so it ends in a copy of
the shared tract. Only a cDNA with SMART sequence at both ends amplifies
exponentially with one primer species. The production PCR therefore draws
the first Primer II A contact on that 3′ switch-derived tract of the
recovered first strand. The second contact forms over the copied 5′ handle
on the new strand. CDS-primed cDNAs carry the same tract at both ends and
follow the same route. The bases between the transcript and the copied
tract are left as a placeholder: the non-templated additions and the rest
of the switch oligo are not printed. Recovery of unamplified hybrids after
the AMPure cleanup is still not quantified.

## 2026-12-21 publisher PDF and published ESI

The user supplied the RSC publisher PDF and the published Electronic Supplementary Information
(browser download 2026-12-21, `user_gel-seq_*`). 🟢 The publisher PDF is the same typeset version of
record as the eScholarship copy already used (word-level comparison differs only in the cover sheet
and download watermarks), so every Experimental value in these notes stands. 🟢 The ESI
“Sequencing and De-multiplexing” paragraph reports MiSeq v3 kits with standard sequencing primers,
27–30 pM loading, at least 50 Read 1 cycles and 8 + 8 index cycles; its positive controls cite the
SMART-Seq v4 manual and Nextera XT 15031942 Rev. E. The ESI prints no oligo sequences. No
discrepancy with the model was found.
