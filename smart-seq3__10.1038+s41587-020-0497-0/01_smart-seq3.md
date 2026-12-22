# SMART-seq3

Hagemann-Jensen et al. (2020), [doi:10.1038/s41587-020-0497-0](https://doi.org/10.1038/s41587-020-0497-0).

The page follows the authors' **Version 3** and shows the standard Nextera XT option also described in the published Methods. The published Methods confirm the preamplification primer bases, and Supplementary Table 1 and Version 3 give the modified orders. The study observations below refer to the Illumina libraries used to reconstruct transcripts in primary mouse fibroblasts from adult tail explants. [Corrected publisher PDF](https://link.springer.com/content/pdf/10.1038/s41587-020-0497-0.pdf) · [Author protocol V.3](https://doi.org/10.17504/protocols.io.bcq4ivyw)

## Oligos and identifiers

🟢 Native dT primer is `/5Biosg/ACGAGCATCAGCAGCATACGA(T)30VN`; native TSO is `/5Biosg/AGAGACAGATTGCGCAATGNNNNNNNNrGrGrG`. The eight degenerate bases carry the transcript UMI. The three terminal G residues are RNA; the 5-prime biotin belongs to the ordering reagent and is not copied as a base modification.

🟢 Fwd PCR primer is `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGATTGCGCAA*T*G`; Rev is `ACGAGCATCAGCAGCATAC*G*A`. The asterisks are two terminal phosphorothioate linkages. Published Table 1 and V.3 agree on the corresponding bases.

## Native molecular route

RT creates first-strand and then template-switched single-strand cDNA; asymmetric KAPA amplification consumes that actual substrate. The selected optional 0.6:1 PEG bead cleanup precedes tagmentation. Nextera XT tagmentation is followed by SDS stripping, the first Phusion extension, twelve index PCR cycles, pooling and 0.6:1 PEG bead purification.

The diagram uses the Version 3 asymmetric preamplification mix and its PEG
cleanup option. The paper's Methods describe 0.1 µM of each preamplification
primer and cleanup with AMPure XP or homemade 22% PEG beads. For the
homemade stock, both sources cite the mcSCRB-seq recipe.
[Published Methods](https://link.springer.com/content/pdf/10.1038/s41587-020-0497-0.pdf) · [mcSCRB-seq, step 27](https://www.protocols.io/view/mcscrb-seq-protocol-p9kdr4w.pdf#page=12)

Retained-TSO molecules carry the 11-base tag and original eight-base UMI. Internal molecules are a separate library class without that UMI. Author protocol V.3, step 13, pools the indexed wells before PEG bead binding and recovers the pooled library by water elution. Both classes are co-purified; they are not physical fractions isolated from one another. Other native end classes retain unresolved recovery rather than being discarded merely for nonamplification.

## Indexing and sequencing ends

Version 3 lists Nextera XT FC-131-1096 and recommends custom 8- or 10-base
index primers. The published sequence library preparation allows ATM or
TDE1 for tagmentation, and either commercial Nextera XT primers or custom
Nextera primers with 8- or 10-base indexes for library PCR. The diagram
uses the commercial option with the printed 8-base family slots. The
index-primer family and the ordered index pair for the selected fibroblast
libraries remain unassigned. Extended Data Fig. 3d separately reports
testing a custom i5 oligo targeting the 5′ tag in fibroblasts.
[Published Methods and Extended Data Fig. 3d](https://link.springer.com/content/pdf/10.1038/s41587-020-0497-0.pdf) · [Author protocol V.3, Materials and tagmentation steps 7–8](https://doi.org/10.17504/protocols.io.bcq4ivyw)

The retained 5′ fragment gets its S5 arm and adjacent mosaic end from
the preamplification primer. The illustrated fragment retains that end
and receives the opposite S7 transfer arm from Nextera XT. The internal
example receives both S5 and S7 arms by tagmentation. These selected
fragment classes are inferred from the source primer orders and required
PCR contacts. The partial pre-extension views omit the short mosaic-end
partners and exact stagger at each cut. The first Phusion extension
supplies the reciprocal sequences used by the index primers.

Illumina lists the S5 transfer strand as `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG`
and the S7 transfer strand as `GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG`,
both in 5′→3′ orientation. Illumina also prints the two standard primer
families in 5′→3′ orientation.

- S5 primer: `AATGATACGGCGACCACCGAGATCTACAC[i5]TCGTCGGCAGCGTC`
- S7 primer: `CAAGCAGAAGACGGCATACGAGAT[i7]GTCTCGTGGGCTCGG`

The 3′ S5 and S7 arms anneal to the filled products. The 5′ tails supply
P5, P7 and the sample indexes. The readout places compatible sequencing
contacts on both indexed classes. Read 1 at the retained 5′ end encounters
the TSO tag and transcript UMI. The internal class provides transcript
coverage without the original UMI. [Illumina adapter sequences, document 1000000002694 v22](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm)

The paper reports paired-end sequencing of 369 primary mouse fibroblast
libraries for transcript reconstruction. Its read-processing rule finds
the 11-base tag at the start of Read 1, uses bases 12–19 for the UMI, and
uses bases 23–150 for cDNA in the described paired-end configuration. The
mate of a tagged fragment samples a position in the transcript set by the
tagmentation cut. [Published Fig. 2 and Methods](https://link.springer.com/content/pdf/10.1038/s41587-020-0497-0.pdf)

## Deposited preparations and remaining questions

The corrected article names and links ArrayExpress E-MTAB-8735. The
published Methods report 150 bp as their paired-end setting. Figure 2
identifies the fibroblast libraries as paired-end. Their individual
instrument, adapter stock, index orders, sample assignments and index
acquisition settings remain open. The optional final gel selection in
Version 3 is outside the illustrated branch. [Corrected article, Data availability](https://link.springer.com/content/pdf/10.1038/s41587-020-0497-0.pdf) · [E-MTAB-8735](https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-8735/)

## Critical implementation follow-up (2026-10-18)

Retained the independent RNA template beside first-strand and switched cDNA. The PCR output includes an RNA-derived molecular population with unresolved thermal fate and later cleanup recovery; this conceptual class distinction does not assert physical isolation. Copied TSO orientation was rechecked against complement_segments: it already reverses order and complements bases while preserving UMI feature identity.

## Whole-cDNA preamplification audit

Version 3 lists the protected primers in Materials (PDF text lines 75–121)
and specifies a single asymmetric PCR mix and program in step 6 (lines
563–745). Published Supplementary Table 1 also records the oligo bases
(Overview of Conditions sheet, oligo and forward and reverse PCR columns).

On the representative switched single strand, the forward primer pairs
over all 19 bases of the copied TSO handle. The 3′ end of its mosaic-end
sequence contributes eight of those bases. The first copy retains the
transcript UMI and makes the full 20-base dT-derived site for the reverse
primer. Extension from that new site supplies the complementary strand
with the full forward primer site. The three views track molecular stages
of the same PCR mixture. RNA remains co-carried, and its thermal fate
remains unassigned. Insert sequence and length vary across transcripts.

Author protocol V.3, steps 9–12, uses the measured cDNA concentration
to calculate a water dilution, transfers 1 µL of cDNA to the
normalization plate, and then transfers 1 µL at 100 pg/µL into
tagmentation. The graph follows those two transfers and the dilution
between them. Reserve volumes and optional QC remain unassigned.
[Author protocol V.3](https://doi.org/10.17504/protocols.io.bcq4ivyw)

Author protocol steps 9–10 measure a separate cDNA aliquot using
QuantiFluor and dsDNA standards. The fluorescence-derived concentration
sets the water addition for the normalization aliquot. The analytical
material stays outside the tagmentation branch.
[Author protocol](https://doi.org/10.17504/protocols.io.bcq4ivyw)


Smart-seq3 published preamplification and Table 1 primer orders. The forward-copy view retains the original biotinylated switched strand beside its daughter. The reverse primer uses the new strand’s copied dT-handle site.
