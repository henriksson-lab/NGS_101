# NEBNext Ultra II Directional RNA

The native graph follows E7760/E7765 manual **v7.0_4/25**, Section4, starting from DNA-free purified mRNA or rRNA-depleted RNA. This capped pass read one original and reran the mandatory bundle primer scraper. The manifest identifies the official NEB manual (md5 `382bb43f3f78b395d790b83d1942e250`). Historical source-review status is unchanged.

🟢 Source order is random-primed fragmentation at94°C, first-strand synthesis with Strand Specificity Reagent (25°C10min,42°C15min,70°C15min), dUTP-Mix second-strand synthesis16°C60min,1.8X bead cleanup, EndPrep20°C30min/65°C30min, native nonindexed-adapter ligation20°C15min, USER directly in the ligation tube37°C15min,0.9X cleanup, Q5 enrichment6–13cycles depending on input, and0.9X postPCR cleanup. The selected route is Section4; enrichment/depletion/FFPE alternatives remain outside this pass.

🟢 Random Primers (E7422) are a kit component. 🔴 The E7760/E7765 manual (component table and §4.1) prints neither their length nor their sequence; a random primer has no fixed sequence, so the only open fact is length/composition. NEB's web FAQ "What is the composition of the random primers" (search summary: random hexamers) returned HTTP 403 on 2026-12-20 and was not read, so no hexamer length is drawn. The second-strand reaction names a dUTP-containing buffer and enzyme mixture; it does not establish a separate primer species or prove that a named buffer contains a primer pool. Strand Specificity Reagent (E7766) is a first-strand reagent whose composition NEB does not disclose in the manual.

🟡 USER processing of the native dU-bearing second strand and adapter is inferred. The inspected manual names USER and its placement but does not establish exact cuts, complete second-strand destruction, or physical depletion of every cleaved species. The graph preserves first-strand DNA, the physical dU-bearing original/possible fragments, independent RNA-derived material and unassigned cleavage products. The actual USER-treated population enters PCR; a normal daughter-library reference is a separate product. Original/co-carried populations have unresolved recovery through the later source beads.

## E7335 oligo option

The kit manual delegates the adapter and primers to a separately sold
oligo kit (§§4.6 and 4.8). This reference depicts E7335 Set 1 and
uses its Index 1 primer as a concrete reagent example. The Index 1
primer carries `CGTGAT`, with expected index read `ATCACG` in
the vendor reference. The adapter has a 5′ phosphate, an internal dU,
and a terminal 3′ dT connected by a phosphorothioate bond. The printed
universal and index primers each have the same bond modification
before terminal 3′ dT.

The ligation diagram displays the local dA:dT contact. After USER,
the stem-loop sequence yields two derived adapter arms. The reference
follows the displayed first-strand region into PCR and shows the
primer-derived amplicon with the selected example index. The model
retains separate dU-marked strand and RNA-related product populations.
The complete ligated molecule, first-copy pairing and acquired run
remain open. No public sequencing reads were examined.
[NEBNext Multiplex Oligos v8.0, pp. 5 and 9](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf)
[NEB USER enzyme](https://www.neb.com/en-us/products/m5505-user-enzyme)

## Final library recovery and quality control

The E7760/E7765 manual v7.0 sections 4.9–4.10 distinguish bead binding,
washed bead retention, and transfer of 20 µl of cleared library eluate
after adding 23 µl of elution buffer. The schematic now shows these
physical handoffs and a separate 1 µl Bioanalyzer aliquot. The manual
calls for another bead cleanup only when the quality trace shows
primer or adapter-dimer peaks. The graph follows the route where a
repeat is unnecessary.
[NEB kit manual](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7760_e7765.pdf)


Section 4.1 adds the kit Random Primers before RNA fragmentation and
priming. Section 4.2 adds the enzyme and strand-specificity reagents
to the resulting mixture, which carries the same primer stock into
first-strand cDNA synthesis. NEB does not print the primer length;
priming positions on the RNA are random by design.
