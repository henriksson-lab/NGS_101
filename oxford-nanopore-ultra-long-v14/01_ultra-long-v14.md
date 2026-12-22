# Oxford Nanopore Ultra-Long DNA Sequencing Kit V14

## 1. What it is

SQK-ULK114 begins with ultra-high-molecular-weight genomic DNA, deliberately uses a very
dilute fragmentation mix to create few cuts, attaches Rapid Adapter, and recovers the
extremely long adapted DNA by precipitation rather than bead manipulation. The protocol
targets read-length N50 above 50 kb and is PCR-free.

Commercial defining source: Oxford Nanopore, “Ultra-Long DNA Sequencing Kit V14
(SQK-ULK114),” ULK_9177_v114 Rev Q, 6 November 2025.

## 2. Source read

- 🟢 [Oxford Nanopore protocol ULK_9177_v114](https://nanoporetech.com/document/ultra-long-dna-sequencing-kit-sqk-ulk114), including extraction, tagmentation, Rapid Adapter attachment, precipitation cleanup and loading.
- 🟢 Oxford Nanopore, *Chemistry Technical Document*, CHTD_500 v1 rev AV, ultra-long kit description and reagent table (text lines 421–423 and 2124–2125), plus adapter table (lines 2081–2087).

Bounded re-read 2026-10-17 (round breadth-first-14): protocol lines 164–297
(identity, workflow overview), 1166–1290 (tagmentation and RA attachment),
1291–1403 (precipitation clean-up) and 1453–1480 (library loading mix); CHTD lines
248–251, 379–423 and 2068–2126.

## 3. Molecular workflow

🟢 Six million cells are extracted to uHMW DNA. The protocol mixes 750 µl DNA with
250 µl Fragmentation Mix diluted 6:244 in FRA Dilution Buffer. It incubates 10 min at
room temperature, 10 min at 75 °C and at least 10 min on ice. Five microlitres of Rapid
Adapter are added and incubated 30 min at room temperature.

🟢 The reaction must be cooled on ice before Rapid Adapter is added "to prevent
denaturing the enzyme" (protocol note after the incubation table); the enzyme is not
named. FRA Dilution Buffer (FDB) is modelled as the dilution condition.

🟢 The library is recovered by adding a Precipitation Star and 500 µl Precipitation
Buffer, rotating 20 min, aspirating the supernatant and eluting in 300 µl Elution
Buffer overnight (at least 12 h). 🟡 Precipitation is not an adapter-specific selection,
so the model keeps unadapted tagmentation products as an unresolved carried fate
rather than a physical discard; only the aspirated supernatant is discarded. Wide-bore tips and slow mixing preserve molecule length. This cleanup is part
of why the ultra-long workflow differs from ordinary rapid preparation.

🟢 The published Rapid Adapter strand is `CCTGTACTTCGTTCAGTTACGTATTGCT`.

🟢 The technical document says the transposase fragments and tags DNA, then the
motor-loaded Rapid Adapter attaches to those tags without an enzyme. The tag bases,
exact tag–adapter junction and complete motor-bearing assembly remain open. The
attachment reaction shows the known RA strand as a separate component of the
motor-loaded reagent. The sequence comes from the kit family's RA entry in
CHTD_500 v1 rev AV, 24 July 2026, section 15. Section 16 identifies RA as the
motor-bearing reagent that attaches to the FRA-derived tag. 🔴 ONT does not print
the FRA transposase-adapter (tag) sequence, a second RA strand, the motor protein or the
enzyme-free chemistry that joins RA to the tag (CHTD §§15–16, 2026-12-20 re-check), so
the page draws the RA strand beside the tagged DNA rather than at a junction. A bounded
public-read check of RA read-through at read starts is the remaining route to place it. The document prints
the same top sequence for other adapter classes, which have their own distinct
or unassigned second strands. [ONT Chemistry Technical Document](https://oxfordnanoporedx.com/document/chemistry-technical-document)


## 4. Sequencing entry

🟢 No sequencing primer binds. A motor in the Rapid Adapter meters the attached strand
through an R10.4.1 nanopore. The PromethION loading step uses 90 µL of
the recovered library with 100 µL Sequencing Buffer UL and 10 µL Loading
Solution UL, followed by 30 minutes at room temperature. The graph shows
one load and keeps the remaining library available for further loads or
storage. Flow-cell priming uses its own mixture.
[Oxford Nanopore, protocol §9](https://nanoporetech.com/document/ultra-long-dna-sequencing-kit-sqk-ulk114)

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 Same FRA tag as the Rapid V14 page: `GCTTGGGTGTTTAACC` + MuA end, from ONT's Dorado RAD template applied to ULK114 (class b), MuA identity inferred (class d). The printed RA top strand stays as class a.

🔴 Still not published by ONT (class e): the chemistry joining the Rapid Adapter to the tag, which bases meet at that joint, the tag's complementary strand, the adapter bottom strand and the motor. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
