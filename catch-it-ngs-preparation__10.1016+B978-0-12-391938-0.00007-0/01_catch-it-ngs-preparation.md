# CATCH-IT NGS preparation — source retrieval boundary

Defining DOI: https://doi.org/10.1016/B978-0-12-391938-0.00007-0

**Uncollected: no usable defining chemistry original.**

Final exact PubMed-linked Elsevier original route returned no article content (11characters oftext); standard DOI route no open fulltext. No usable chapter original acquired.

Coordinator read PubMed22929769 administrative identity and abstract: published2012MethodsEnzymology513:169–184 and paired-endSolexa library preparation. This establishes identity/NGS intent, not detailed preparative chemistry. The actual linked Elsevier original was selected and attempted; no earlier microarray article or time-ChIP recipe substituted.

The initial sandbox metadata DNS failure was an environment issue. Corrected escalated metadata and subsequent standard fetches were used before declaring the retrieval boundary above. Source blockage is based on actual terminal source-tool outcomes, not placeholder metadata.

Mandatory bundle oligo scraper returned0hits/0sourcefiles; that does not establish absent sequences or reactions. No molecular graph, reaction model, missing-information claim or published-source error is asserted. This bounded source pass is closed; actual defining main is requested for later curation.

## Author-hosted original and custom paired-end library

The retrieval history above predates access to the [author-hosted typeset chapter](https://research.fredhutch.org/content/dam/research/henikoff/publications/2012%20measuring%20genome%20wide.pdf). The DOI printed on page 169 establishes identity. Sections 3.2–3.7 on pp. 180–183 describe the custom paired-end oligos and the downstream library preparation from enzymatically digested chromatin DNA. The chapter’s Drosophila S2 route supplies the specimen context.

🟢 Section 3.2 prints the four oligos 5′→3′. The asterisk denotes a phosphorothioate bond immediately before the final base.

| Oligo | Sequence |
|---|---|
| PE adapter 1 | `[Phosphate]GATCGGAAGAGCGGTTCAGCAGGAATGCCGA*G` |
| PE adapter 2 | `ACACTCTTTCCCTACACGACGCTCTTCCGATC*T` |
| PE forward primer | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATC*T` |
| PE reverse primer | `CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATC*T` |

1. Repair and 5′-phosphorylate the fragmented duplex. Extract and column-purify the DNA (§§3.3–3.4).
2. Add one untemplated 3′ dA to each strand at opposite ends with exonuclease-deficient Klenow and clean up (§3.5).
3. Ligate the annealed PE adapter to the dA-tailed ends, using its single 3′ dT overhang. Clean up with AMPure XP (§3.6).
4. Amplify the adapter-ligated DNA with the two PE primers. Perform the post-PCR bead cleanup and check the library size distribution (§3.7).

🟡 The two published adapter strands yield a 13-base paired stem. In a representative doubly ligated molecule, either strand read 5′→3′ is adapter 2, the chromatin-derived interval, one added dA, then adapter 1. The reverse primer can pair across the latter junction using its 33-base 3′ suffix. Copying produces the complement of the full 33-base adapter 2 at the upstream end. The forward primer’s 33-base 3′ suffix pairs to that copy. Thus the two full landing intervals occur in successive precursor states. The private model checks the adapter annealing and both ordered primer matches.

Section 3 cites Quail et al. for the established Illumina PE enzymology and Henikoff et al. for short-fragment retention. The latter’s published method describes pre-PCR AMPure depletion of free adapters and short-fragment retention, consistent with the chapter’s local cleanup. The chapter also attributes its low-temperature PCR extension to López-Barragán et al. The cited López-Barragán extension-temperature comparison remains a separate source-review target. The custom route uses the oligos printed in the chapter itself. Its commercial-reagent alternative remains outside this molecular model.


## Historical paired-end primer compatibility

The [Illumina legacy PE DNA oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm) prints the same base strings as §3.2 for both adapters and PCR primers. The table is used for base-sequence comparison. The chapter's phosphorothioate specifications remain authoritative for its custom oligos. [Quail et al., Fig. 1 and “A-tailing, ligation and size selection”](https://doi.org/10.1038/nmeth.1270) describes the compatible paired-end chemistry and reports the terminal phosphorothioate in its own adapted design. The chapter uses its own cleanup and gives its own oligo specifications.

🟡 Copying through the successive PCR contacts yields the representative final duplex. The legacy Illumina PE Read 1 and Read 2 primers uniquely match it in opposite orientations, with each 3′ end directly adjacent to the chromatin insert. This is a compatibility check for the documented library shell. The chapter's actual sequencing-primer stock and read cycle count remain to be established. No sequencing files were sampled.

## PCR handoff in the defining chapter

Sections 3.6–3.7 transfer the post-ligation AMPure eluate into Phusion HF
PCR with the two §3.2 primers, dNTPs and HF buffer. The chapter gives a
12–18-cycle amplification range. Figure 7.4 identifies the sequencing
instrument for the example Drosophila S2 libraries as HiSeq 2000.
The private preview now draws the ordered 33-base contacts within PCR.
The exact cycle count for the selected library, acquired sequencing
cycles and complete linked-source review remain open. No reads were
sampled.
[Teves et al., §§3.6–3.7 and Figure 7.4](https://research.fredhutch.org/content/dam/research/henikoff/publications/2012%20measuring%20genome%20wide.pdf#page=14)
