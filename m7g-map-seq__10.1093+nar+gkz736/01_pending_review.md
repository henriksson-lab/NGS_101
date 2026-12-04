# m7G-MaP-seq — human small-RNA library component

Enroth et al. describe a small-RNA library route for treated human, yeast and
Arabidopsis RNA. This private model selects the conventional human RNA route,
starting after the study's reduction and RNA recovery. The paper names the
NEBNext Multiplex Small RNA kit and describes its own pooled E-Gel selection,
ethanol recovery and NextSeq sequencing.
[Defining published article](https://doi.org/10.1093/nar/gkz736)

The vendor's July 2025 revision 9.0 gives a compatible adaptor family and
reaction order. The displayed 3′ adaptor carries its 5′ adenylate and 3′
amine block. The computed RT-primer pair covers the 21-base adaptor body
before the kit's 5′ RNA adaptor ligation. The graph follows the resulting
first-strand cDNA through PCR, pooling, gel selection and ethanol recovery.
The chemistry and oligos attributed to the vendor guide are conditional
because the 2019 article does not identify a kit revision or index member.
[NEBNext Multiplex Small RNA manual](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf?rev=d0964a2e637843b1afcb9f7d666d07b2)

The entry remains notes-only. Historical kit orderings, PCR footprints,
study index assignments and acquired cycles are open. The separate custom
total-RNA and mRNA library routes were outside this pass. The local source
cache is read-only and has no bundle for this slug. The published PDF and
vendor manual were read through browser-accessible originals. The repository
scraper could not run on the missing cached bundle.

## Conditional first PCR copy

The NEB manual, §5 and the primer table on p. 20, identifies the
universal SR primer and the indexed primer family. The reference
checks 21 bases of the SR primer against the copied 5′ adapter on
the first-strand cDNA. It then checks the 21-base shared suffix of
the indexed primer against the newly copied RT arm. The vendor
prints a terminal phosphorothioate bond in both PCR primer families.
The historical kit revision, actual index member and full product
remain unassigned. No reads were sampled.
[NEBNext Multiplex Small RNA manual, primer table](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf?rev=d0964a2e637843b1afcb9f7d666d07b2#page=20)
