# CapSeq — capsule-based single-cell RNA sequencing

## Current bounded publication decision (2026-10-30)

🟢 The exact cached author-deposited GEO original `geo-GSM8830586-self-quick.txt` is available and was read at accession/date fields, library protocol14–15, processing18–25, instrument34 and library/series fields35–37/62. The previous source-review `geo_library` unavailable status is stale and is corrected. This is a usable September2025 sample record, not a newly retrieved source or a complete Science version. It describes WBC handling and a downstream library route starting with already amplified cDNA, including the source modified adapter pair, FS/end preparation, ligation, indexed PCR and SPRI transfers. Exact upstream capsule/cDNA production and the TableS25 indexing-primer bodies are not reconstructed by that record.

The processed Read1 layout follows linker removal and read reassembly; it is not an acquired-cycle or whole-molecule declaration. The Science defining full article/SI remains an actual manual source target in the manifest. Final-VOR applicability is unresolved; the preprint, later patent, later GEO sample and CapMux claims are not substituted for it. The old failed source routes below are history, not new access attempts or evidence that relevant information is absent.

The private downstream graph implements this GEO sample's preparation from
already amplified human white-blood-cell cDNA through fragmentation, end
preparation, the custom adapter, indexing PCR and recovery. The input explicitly
records the unvalidated upstream capsule-derived cDNA origin. The model pairs
the printed adapter over a 12-base stem and shows its 3′ dT beside the kit's
complementary 3′ dA substrate overhang. All three original terminal modifications
are retained on their respective physical strands. The vendor guide is used
for the E7805S end-preparation mode. The deposited custom adapter and
sample-specific recipe control the downstream chemistry.
[GEO GSM8830586](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8830586)
[NEBNext Ultra II FS guide](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale6177-e7805.pdf?hash=633520E477BEFF793DD3D25971E69207&rev=cfd70057c01446f7bbdeea0efc8d70d9)

The entry remains notes-only. Science full text, supplement applicability,
Table S25 primer geometry, and the upstream capsule reactions remain open.
The processed read layout supplies no acquired cycles for the private graph.

## Earlier reference notes (history)

The source scopes and versions in the following older notes are retained as history. Their preprint-derived chemistry is not active authority for the published Science preparation without a verified applicability boundary.


> **Evidence marks:** 🟢 stated in a source examined here · 🟡 interpretation or
> derived consequence · 🔴 unresolved. This is a reference note, not a finished
> base-by-base schematic: the barcode oligo tables cited by the methods still need review.

**Defining paper:** Baronas D, Norvaisis S, Zvirblyte J, et al., including Mazutis L.
"High-throughput single-cell omics using semipermeable capsules." *Science* (online
2025; issue 2026), doi:[10.1126/science.ady7227](https://doi.org/10.1126/science.ady7227).
The author's [2025 bioRxiv preprint](https://doi.org/10.1101/2025.03.14.642805)
explicitly names the RNA workflow **CapSeq (Capsule-based RNA-Sequencing)**. 🟢

## Sources examined and access boundary

| Source | What could be checked | Limit |
|---|---|---|
| [Science paper](https://doi.org/10.1126/science.ady7227) and [PubMed record](https://pubmed.ncbi.nlm.nih.gov/41411411/) | identity, publication, authors, abstract | full Science text and supplement were not accessible to the source fetcher |
| [bioRxiv preprint, version 1](https://www.biorxiv.org/content/10.1101/2025.03.14.642805v1.full) and [PMC mirror](https://pmc.ncbi.nlm.nih.gov/articles/PMC11957016/) | full preprint, Supplement 1 methods and Supplement 2 figures, fetched via `tools/get_sources.py` into `$CHEM_DATA/sources/` | methods cite Tables S21–S25, but these oligo tables are absent from the two archived supplementary PDFs |
| [Authors' analysis repository](https://github.com/mazutislab/capseq) | repository scope and link to the STARsolo wrapper | analysis code is not an oligo-ordering source |
| [GEO GSE291189](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291189), especially [GSM8830586](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8830586) | submitter's library construction description, two adapter oligos, read processing lengths | record text (`form=text`) re-read 2026-10-17: adapter pair, 95 °C 2 min anneal, Ultra II ligation 15 min 20 °C, 12-cycle KAPA HiFi indexing PCR with primers from Table S25 and the STARsolo positions confirmed verbatim; does not give Table S25 or the complete upstream R1–R3 oligo designs; no raw reads were examined |
| [WO2026190526A1](https://eureka.patsnap.com/patent/WO2026190526A1), Example 3 and Tables 1–5 | later inventors' disclosure names CapSeq-REV/FWD, TSO, hairpin, BC1–BC3 plates and downstream adapter; its adapter pair and processed layout agree with GEO | only the PatSnap HTML rendering was reachable (2026-10-17; Google Patents 404, PATENTSCOPE page script-only); it merges table rows and misrenders `µL` as `pL`. Its Example 3 text matches preprint Supplement 1 and also states NextSeq 2000 R1 43 / i7 6 / R2 89 cycles. Each sequence and the cycle numbers need checking against the patent PDF and the Science supplement before transcription into a model |

`tools/get_sources.py --slugs capseq__10.1126+science.ady7227` retrieved the
preprint, both supplementary PDFs and PMC XML. The Science publisher text remains
`(manual)` in the source manifest. 🔴

## What is new

🟢 The biological partition is a **semipermeable capsule** with a liquid core. Cells
are isolated, lysed and washed in separate capsules, retaining individual RNA while
diffusible inhibitors can be removed. Barcoding then uses plates for successive
split-and-pool rounds. The capsule is a reaction compartment, not a sequence segment.

🟢 The preprint's Results section gives this order:

1. Isolate one cell per semipermeable capsule; lyse and wash to obtain an individual
   transcriptome in each capsule.
2. Distribute capsules into a 96-well plate (approximately 1000 capsules per well).
   Reverse transcribe poly(A) RNA with a poly(dT) primer carrying barcode round **R1**
   and a **UMI**.
3. Pool and redistribute capsules into a second plate. Ligate barcode round **R2** to
   cDNA.
4. Repeat the split-and-pool ligation for barcode round **R3**.
5. Pool and divide capsules into sublibraries. Add sequencing barcode round **R4** by
   indexing PCR, then sequence and group reads by the R1–R4 combination.
6. 🟢 In the [GSM8830586 submitter protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8830586), amplified cDNA is fragmented and end-repaired/dA-tailed with NEBNext Ultra II FS, ligated to an adapter duplex, then amplified with two indexing primers (the submitter refers to **Table S25**; 12 cycles with 2X KAPA HiFi HotStart ReadyMix, 54 °C annealing). This is a downstream library-preparation stage after the capsule barcoding. Its order and exact adapter sequence must be represented before a final construct can be drawn.

🟡 The four rounds identify a cell by its route through wells and sublibraries;
the UMI identifies original RNA molecules within that cell. The paper reports over
10 million combinations and an approximately 300,000-cell run at a 1% multiplet
rate. Those capacity figures do not define the base lengths of the barcodes.

🟢 Supplement 1, "CapSeq procedure" (PDF text lines 276–340), confirms the three
barcoding reactions, then RNase H/A/T1 digestion of the RNA:cDNA hybrid, overnight
Hairpin-TSO ligation with T4 DNA ligase, and 15-cycle cDNA PCR *inside capsules*
before capsule dissolution. The later patent and GEO also discuss a no-hairpin
comparison; keep this variant separate until its full oligos are verified. 🔴

## Oligos and molecular geometry still to establish

| Component | Established here | Still required for a molecular model |
|---|---|---|
| R1 reverse-transcription primer | 🟢 poly(dT), first barcode and UMI are present; GEO processing reports BC1 8 nt and UMI 8 nt in the *processed read* | 🔴 full 5′→3′ oligo including modifications, spacer/handle and anchored versus unanchored dT |
| R2 and R3 ligation oligos | 🟢 attached in two successive ligation rounds; GEO processing reports BC2 10 nt and BC3 8 nt in the *processed read* | 🔴 exact sequences and modifications, bridge/splint design, end polarity and sealed junctions |
| Post-amplification library adapter | 🟢 submitter gives two modified oligos verbatim below | 🔴 source-confirmed relationship of this adapter to the earlier barcoded cDNA, including exact junction after end repair |
| Template-switching oligo, hairpin and cDNA PCR primers | 🟢 preprint Supplement 1 prints the TSO verbatim below and names Hairpin-TSO, CapSeq-REV and CapSeq-FWD | 🔴 verify hairpin and PCR primer sequences in the cited Tables S21–S25 or the patent PDF |
| R4 indexing PCR primers | 🟢 sublibrary barcode introduced by PCR; GEO points to Table S25 | 🔴 primer sequences and index position |
| Final library and sequencing | 🟢 paired-end NextSeq 2000 data in GEO; processed Read 1 carries BC3–BC2–BC1–UMI after linker removal | 🔴 complete unprocessed read structure, primer binding sites and exact cycle layout |

🟢 The [GSM8830586 construction protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8830586)
gives this adapter pair in IDT notation, both HPLC purified:

```
forward ligation primer  /5Phos/GATCGGAAGAGCACACGTCTGAACTCCAGTCAC/3ddC
reverse ligation primer  /5AmMC6/GCTCTTCCGATCT
```

The submitter says the pair is annealed before ligation to fragmented, repaired,
dA-tailed cDNA. The 5′ phosphate, 3′ dideoxy C and 5′ amino modification are part of
the transcribed oligos, not plain DNA bases. 🟢 The same GEO entry says barcode linker
sequences were removed from Read 1 before the processed layout
`BC3[8 nt]–BC2[10 nt]–BC1[8 nt]–UMI[8 nt]` was supplied to STARsolo. That is an
analysis layout after trimming; it is not an exact unprocessed molecule or run recipe.

🟢 Supplement 1 (PDF text line 282) prints the template-switching oligo as
`/5Biosg/AAGCAGTGGTATCAACGCAGAGTACATrGrGrG`. Its 5′ biotin and three
3′ RNA guanosines are source-declared modifications. The same supplement refers
to the 96-well BC1, BC2 and BC3 oligos in Tables S22–S24 and the Hairpin-TSO in
Table S21; those tables are not present in its two PDF attachments. 🔴

Do not substitute the ligation geometry or barcode sequences of SPLiT-seq, sci-RNA-seq,
or the Atrandi genome barcoding kit. Their similar split-and-pool topology does not
establish the CapSeq oligos. 🟡 The authors' analysis pipeline or deposited FASTQ may
help check read-cycle boundaries, but observed reads alone do not establish an ordering
oligo's modifications, ligation ends or all invariant bases.

The [later CapMux paper](https://www.frontiersin.org/journals/bioinformatics/articles/10.3389/fbinf.2026.1846065/full)
describes a **split** UMI (U1/U2), while the older GEO processing description combines
it into one 8-nt UMI after linker removal. 🟡 These can be consistent views of one
construct, but that relationship must be checked against the unprocessed read and
the primary oligo table. The newer GEO sample
[GSM9578506](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9578506)
(series GSE324486; record text read 2026-10-17) reports raw Read 1 positions: 🟢
"bc1:{start: 32, len: 8}, bc2:{start: 18, len: 10}, bc3:{start: 5, len: 8}, umi1:
{start: 1, len: 4}, umi2: {start: 40, len: 4}" (CapMux pipeline, NextSeq 2000). 🟡 Read
as 1-based positions, this leaves 5- and 4-nt gaps (13–17, 28–31) for invariant linkers
and ends at cycle 43, the Read 1 length in the patent rendering; the 34 informative
bases equal the BC3[8]BC2[10]BC1[8]UMI[8] processed layout of GSM8830586. Neither the
base convention nor the linker bases are stated, so this is a consistency check, not a
substitute for the synthesis oligos. Its library-preparation text repeats the
GSM8830586 adapter pair and conditions, and is internally inconsistent about the
indexing PCR ("amplified by 11-cyles of PCR … 12-cycles [98 ºC 20 s, 54 ºC 30 s,
72 ºC 20 s]"); this is a GEO submitter-text discrepancy, not a Science value.

🔴 Acquired cycles remain unassigned. The only cycle numbers seen so far
(Read 1 43, i7 6, Read 2 89, "depending on instrument and sequencing reagent kit")
come from the PatSnap rendering of the later patent, not from the Science paper or
GEO; they are a lead for the read layout, not a model value.

## Deferred follow-up 2026-10-17 (round deferred-followup-02)

Routes for the published Science text and Tables S21–S25, all unsuccessful:
OpenAlex/Unpaywall list only the publisher (no OA copy), the bioRxiv v1 and its PMC
preprint mirror PMC11957016; Europe PMC has PMID 41411411 with no PMCID (not OA);
bioRxiv API shows only version 1 (published-as 10.1126/science.ady7227);
science.org supplement URL `doi/suppl/10.1126/science.ady7227/suppl_file/science.ady7227_sm.pdf`
Cloudflare 403. Patent PDF: Google Patents WO2026190526A1 404, Espacenet original
document 403. Manual URLs: https://doi.org/10.1126/science.ady7227 and the Science
supplementary-materials page. Read instead: GEO GSM9578506 record text (above), now
saved in the source bundle. No oligo or model value changed.

## Next source review

Obtain the Science supplementary oligo tables or the patent PDF; read the detailed
oligo tables and record
every oligo verbatim with its source location. Then construct the RT and ligation intermediates with `lib/`
semantics, attach structured features to R1–R4 and the UMI, and derive the sequencing
layout from the final construct. Until that review, this entry stays `notes` and its
title has no public schematic link.

## Name collision

This **CapSeq** is distinct from the repository's **CAP-seq**
(`cap-seq__10.1371+journal.pgen.1001134`), which uses CXXC affinity capture of
unmethylated CpG-rich DNA. The similar names do not imply related chemistry.

## Local adapter attachment

The private schematic shows the two GEO-declared oligos annealing into one
prepared stock, then an aliquot moving into ligation while the remaining
stock stays separate. The inferred product shows a representative end
with both strand junctions sealed. The cDNA 3′ dA pairs with the
adapter's terminal dT. The ligated strands retain the distal ddC and amino
modifications. The phosphorylated adapter and cDNA termini become
internal at the sealed junctions. The opposite end, unligated or partly
ligated molecules, exact cDNA barcodes, and Table S25 primer contacts
remain unassigned. This remains scoped to the [deposited preparation
GSM8830586](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8830586).

## Patent Table 5 comparison

The public rendering of WO2026190526A1 Example 3 contains a transcribed
Table 5 with a shared p5 primer and a series of p7 indexing primers. The
p7 family has a common 3′ interval complementary to the distal bases
of the phosphorylated adapter oligo printed in GSM8830586. The private
contact view checks that interval. It does not assign a patent index,
the terminal bond chemistry, or the shared p5 contact to the GEO library.
The published Science Table S25 and the original patent PDF still need
inspection. No public sequencing reads were sampled.
[Patent Example 3 and Tables 1–5](https://patents.google.com/patent/WO2026190526A1/en)


### Archive and source scope at checkpoint 13440

The [CapSeq white-blood-cell run record](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX27885710) reports six paired NextSeq 2000 runs, SRR32577150–SRR32577155, each with a mean of 123 deposited bases per spot. GEO reports the order and lengths of cell barcodes and UMI in reassembled Read 1. The mate split, acquired cycles, and index placement remain open. The official supplementary Methods PDF and Tables S1–S26 ZIP both returned HTTP 403. No reads were sampled.

### Per-mate layout in the deposited library

The experiment record SRX27885710 identifies six runs from the selected
GSM8830586 white-blood-cell library. Each run stores fixed lengths of
34 bases for Read 1 and 89 bases for Read 2. Read 1 corresponds to the
cell-identifier read used in the submitter's processing, and the second
mate's transcript role is inferred from that processing and the
gene-count analysis. The 34 stored bases match the reported combined
barcode and UMI width. The archived lengths leave the original linker
positions, instrument settings and Table S25 primer contacts unresolved.
[GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8830586) ·
[SRA experiment](https://www.ncbi.nlm.nih.gov/sra/SRX27885710)
