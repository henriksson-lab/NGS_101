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

Section 3 cites Quail et al. for the established Illumina PE enzymology and Henikoff et al. for short-fragment retention. The latter’s published method describes pre-PCR AMPure depletion of free adapters and short-fragment retention, consistent with the chapter’s local cleanup. The chapter also attributes its low-temperature PCR extension to López-Barragán et al. The deferred source review covers these method details and the historical sequencer-specific read geometry. The custom route uses the oligos printed in the chapter itself. Its commercial-reagent alternative remains outside this molecular model.
