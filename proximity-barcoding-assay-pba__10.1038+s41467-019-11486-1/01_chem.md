# Proximity barcoding assay: selected exosome preparation

Wu et al. (2019), **Profiling surface proteins on individual exosomes using a proximity barcoding assay**, DOI10.1038/s41467-019-11486-1.

## Sources and scope

🟢 Published PMC6710248, Fig1/Methods163–187 and tag-meaning paragraphs; published SI MOESM1 Note1/Table1, selected whole orderings, with original p11 checked for modified blocker and row assignments. Two originals; investigation closed. Mandatory scraper ran. No complete linked-source or absence audit. The private incomplete graph selects exosome PBA rather than the separate streptavidin validation or SP-PLA experiments.

## Distinct preparation and identifiers

🟢 Each antibody DNA carries an eight-base proteinTag and an eight-base random moleculeTag (UMI). A separate circular padlock contains a fifteen-base random complexTag, amplified into uracil-containing RCA bundles. Antibody-labelled exosomes bind CTB-coated wells; nearby reporters hybridize to one RCA bundle and copy its complexTag by T4-polymerase extension. The model does not import MPX, add a second pixel round, or infer that barcode collision/neighbor capture is impossible.

## Source orderings and chemical marks

🟢 Ab1: `/5ThioMC6-D/AAGCGTGTGATTCCTAGTAATGAACAATGGNNNNNNNNTGCTATTATGATGTCTCAGGT`.
Padlock: `5′/Phos/GCTATTATGATGTCTCAGGUNNNNNNNNNNNNNNNAGAUCGGAAGAGCGTCGTGTAGGGAAAGAGTGTCTAGTGCTGGATGATCGTCC`.
Ligation template/RCA primer: `CTGAGACATCATAATAGCGGACGATCATCCAGCACT`.
Blocking oligo, original p11: `CTAGTGCTGGATGATCGTCCmUmUmUmUmU` (five 2′-O-methyl RNA bases).

🟢 Literal padlock U characters and phosphate are preserved; the terminal blocker mU modifications are not silently changed to DNA dU. The helper retains one complete Ab1 ordering, with its fixed proteinTag located from the published underlining and its random UMI. The full forty-conjugate pool and antibody-specific proteinTag mapping remain unassembled. Main PCR names pba-fwd/rev, fwd-index/rev-index and library-fwd/rev are not automatically equated to the table's differently named Universal-primer/D-index rows. Table1 starred orderings are explicitly for the streptavidin validation and are not used for exosome PBA.

## Order and physical provenance

🟢 Main163: SMCC antibody activation and separate thiol reduction/desalting precede overnight conjugation/dialysis. The graph starts from the resulting preconjugated pool; this upstream synthesis is described but not reconstructed.

🟢 Main167: padlock/template/T4 ligation37°C30min → ExoI/III37°C30min →85°C20min → RCA-primer adjustment/reannealing37°C20min → phi29 with d(A,U,G,C)TP37°C10min →65°C10min → store−20°C. Whole circular closure, repeat product and enzyme occupancy remain unassembled. Primer adjustment is explicit; the produced co-retained primer component enters RCA without an accidental duplicate use of the original template stock. Source adjustment remains a distinct addition of unassigned amount. Source splinted single-strand closure is typed as known; the complete paired/covalent product state remains unassembled.

🟢 Main175–187: overnight antibody/exosome binding → selected1µl dilution →20µl capture → washes → RCA/blocker37°C15min → washes → T4 extensionRT15min → wash → one Phusion/UNG reaction, first37°C15min then95°C/PCR →1µl allocation to two-cycle indexing → twenty-fold dilution into fresh PCR → fifteen-cycle library amplification → pool/purify → sequence. The model retains untransferred RCA, staining, dilution, amplification and indexed-library stocks; source-unspecified amounts stay unassigned. Washes are physical fates, not perfect-selectivity assertions. Other sample members of the final pool remain unassembled.

🟢 The first UNG/Phusion reaction is one bulk addition, represented by produced same-stock catalyst, primer and buffer components. Index and final-library stages consume co-transferred prior-enzyme components of the selected reaction aliquots; amounts and activity remain unassigned. Main187 names Phusion HF buffer in the final fresh mix, so the model does not infer a fresh polymerase addition from that buffer name. New source primer/buffer mixes likewise contribute produced same-stock components, rather than double-counting stock and free primers. These unresolved PCR boundaries use compound operations, not checked amplification products. Main183 and SI Note1 describe uracil-template inactivation/cleavage and T4 exonuclease suppression of unextended reporters. These are not labelled as physical removal before an actual workup.

## Endpoint and open questions

🟢 Source names MiSeq v2 300 cycles or NextSeq75SE. Exact per-run masks, full circle/extension/product/primer geometry and the mapping of source PCR names remain unassigned locally. Indexing and physical reagent transfers are source-positive; complete NGS readiness is not claimed. The source's singleton/read-count filtering occurs computationally, never as physical removal of DNA. No source-information absence is claimed; linked component originals and complete antibody/sequence mapping remain unreviewed.

## Source-qualified public preparation page

Source-qualified public page adds literal inventory with original selected SourceItem retained and covered. RCA ATP/nucleotides and extension dNTP are actual molecular contributions. Same PCR bulk stock exposes physical nucleotide/dye/DMSO inventory without a new enzyme addition. Actual source PCR pool consumes the selected contribution plus other prepared products, not cloned copies of one product. Prepared exosome/AOC input boundaries remain visible. ProteinTag/sample-index meanings are structured unpositioned metadata; index members/whole primer coordinates remain unresolved. Known complexTag/moleculeTag and five2primeO-methylU blocker remain. No STARRED-STV-only recipe or MPX secondcycle imported.

The public page includes a preparation overview, known molecular components, read scope and a collapsed complete workflow with unresolved-chemistry warnings. Full occupied molecules are not supplied as invented biological sequences. This page is a capped source-supported preparation declaration, not a full linked-original or missing-information audit.


## Visible molecular walkthrough — 16 November 2026

🟢 Re-read published main Methods for separate RCA preparation, exosome capture, proximity extension and amplification. Visually inspected original SI1 Table1 pages10–11: its caption says proteinTag/sampleTag are underlined. Ab1 underlining identifies AACAATGG at bases23–30, before the eight-base moleculeTag. This original graphical evidence resolves the prior unassembled proteinTag boundary for Ab1 without assigning its antibody/pool membership. The blocker retains five terminal 2′-O-methyl U residues.

🟡 Nine visible steps preserve independent reagent and exosome branches. Computed two-repeat RCA excerpts use source dUTP to show uracil-containing DNA, not RNA; finite repeat count and copied reporter flanks/stop remain inferred. UNG base removal and physical cleanup are distinct. Source bulk UNG/Phusion addition and downstream co-transferred catalyst limits remain explicit; no extra fresh enzyme or unverified PCR-name mapping is introduced. Five selected original-source oligo/modification guards complement the existing suite. This is a bounded presentation review, not complete source or reaction validation.


## Local reporter copy

🟡 Main Figure 1c and Methods “Preparation of RCA products” and “Proximity barcoding,” with published Supplementary Table 1 pages 10–11, support a local paired excerpt. The last 20 bases of the Ab1 3′ arm pair to the RCA copy of the padlock’s first 20 bases. The preceding Ab1 base remains beyond the shown template window. The adjacent 15-base complexTag is copied from that same RCA strand while the reporter retains its proteinTag and moleculeTag. The graph's extension consumes the washed reporter–RCA preparation and its visible steps use the paired and copied local states.

Figure 1c describes transfer of a standard amplification motif after complexTag. The inferred local extension shows the copied interval before the blocker contact. Table 1's unstarred Universal primer 1 can pair to that copied interval. The Methods use separate primer names, so this is a conditional contact. The occupied blocker position, terminal copy boundary and complete PCR products remain unresolved. This focused review used the published main article and Supplementary Table 1.

## Local blocker contact

The published Methods describe annealing the blocker to RCA products before reporter extension, and Supplementary Table 1 specifies its 20-base DNA core and five terminal 2′-O-methyl U residues. The core matches the last 20 bases of the source padlock and pairs to their reverse-complement window in the RCA product. The schematic now aligns the blocker and Ab1 reporter to the same representative repeat. The modified tail extends beyond the excerpt. Tail pairing, occupancy and the final polymerase stop remain unresolved. [Published PBA article and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC6710248/)

## Serum exosome library and read boundaries

The representative human serum library uses compatible **unstarred**
oligos from original Supplementary Table 1, pp. 10–11. The Methods
give three stages with different primer names. The published sequences
and selected archived reads support the following assignments as
inferences. Ab1 illustrates the reporter structure. Its antibody
identity and occurrence in this serum read file remain open.

- Table 1 Universal primer 1 can copy the extended reporter from
  its copied motif on the complexTag side. Universal primer 2 can
  extend the resulting strand from the common antibody-conjugate
  side. The two copies complete the TruSeq Read 1 and Read 2 arms.
- The reported two-cycle indexing PCR is consistent with the unstarred
  P5-D506 and P7-D703 orders. These add the full outer P5 and P7 regions
  and their eight-base index words. The 15-cycle library PCR can prime
  within the installed ends using the full P5 and P7 orders listed
  after the Universal primers. Pooling and QIAquick recovery carry the
  indexed duplex to the sequencer. The source does not establish
  an additional fresh polymerase in this last mix.

The published Data availability statement identifies Figshare
10.6084/m9.figshare.7956023. The selected file is
Serum_exosomes_#2.fastq.gz, file 14808791. In the first 20,000
records from compressed bytes 0–2,097,151, all Read 1 sequences are
76 bases, with instrument/run/flow cell NB501365:226:H75YJBGX7.
18,230 headers carry CGCTCATT+TAAGATTA, the reverse complements of
printed P7-D703 AATGAGCG and P5-D506 TAATCTTA. The header records the
index values. Exact sequencing primer orders and instrument cycle
masks remain inferential.

18,024 of the 20,000 reads have the exact 21-base common reporter
capture arm immediately after the 15-base complexTag. Among those
18,024, 16,897 have the exact 24-base opposite reporter contact and
first four copied adapter bases starting at base 53. 17,406 have the
exact AGAT at bases 73–76. This places the compatible moleculeTag
at bases 37–44 and proteinTag at bases 45–52. The 76-base register is
an archive observation. The complete physical ends and primer
identities are inferred from the unstarred orders, the PCR route and
the compatible deposited intervals. Readout from the separate MiSeq
run remains open.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6710248/)
[Official original FASTQ deposit](https://figshare.com/articles/dataset/FASTQ_files/7956023)

## Round 2026-12-20 prose review (unresolved-primers queue)

🟢 The RCA primer is fully specified: the published Methods (PMC6710248 line 167)
state that the RCA primer is "the same oligonucleotide used as ligation template",
whose whole Table 1 sequence the model already uses. What the Methods do not report
is how much template oligo survives the Exo I/Exo III treatment, and therefore how
much primer is added to bring it to 100 nM; the page now says exactly that instead
of "unassigned". The graph labels, which had been written without spaces, were
rewritten as readable text, and temperatures, times and amounts were moved from
step and reagent labels into condition inputs (exonuclease, RCA, UNG, PCR program
and T4 extension steps). Table 1 does not say which antibody carries the Ab1 tag.
