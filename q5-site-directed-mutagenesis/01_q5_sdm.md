# Q5 site-directed mutagenesis / KLD

## Scope and sources

🟢 NEB E0554S instruction manual **Version 2.0_7/20**, retrieved from the revision-pinned official URL declared in `catalogue/extra_sources.tsv`. Read printed pp2–5 (overview, non-overlapping primer geometry, Figure3 and KLD composition) and p7 (control template and primer pair). Ran the primer scraper and checked the two control strings directly in the original text. The external source manifest records the exact URL, size and hash. This is this manual revision, not a claim about every current kit version.

🟢 Oppositely directed primers have adjacent 5′ boundaries for substitution/insertion designs; deletion designs flank the omitted region. PCR gives a linear product. The KLD mixture supplies kinase, ligase and DpnI, allowing phosphorylation, intramolecular ligation and parental-template removal in one incubation. The reaction graph separates these molecular relations for explanation; the drawing does not imply separate successive experimental incubations.

🟢 The manual's control uses a6.7-kb lacZα plasmid with a premature stop codon. The forward oligo is `AACCCTGGCGttAcCcAACTTAATCG` and the reverse is `TTCCCAGTCACGACGTTGTAAAA`. The mixed case is retained verbatim; the control changes more than one base and also removes one BglII site. No unrelated gene, phenotype optimization or complete plasmid sequence is assigned.

## Molecular model

The source control primers are explicit inputs. The parental control is represented as a circular 6.7 kb template; NEB prints its size, the premature lacZα stop at codon 23 and BglII sites at 1948 and 2841 (p7), but no sequence or map. 🟡 The reverse primer is stated to be 100% complementary to it and the forward primer is the mutagenic one; the four lower-case forward bases match the manual's 4-nt substitution (inferred, not stated). PCR yields a partial linear product bounded by the complete written forward primer and reverse complement of the reverse primer, plus parental-template carryover. The intervening plasmid interval is an unknown role, not a measured amplicon length. 🟢 The manual places the two 5′ ends back to back (Figure 3), so the sealed junction is the reverse-complement of the reverse primer followed by the forward primer. Primer coordinates on the template are not printed by NEB; the template map would have to come from the kit's plasmid sequence, which is not in the manual. No missing-disclosure conclusion is made.

KLD phosphorylation and circle sealing retain that intended product order. DpnI acts on a separate parental-template class; the source names template removal but that claim does not establish zero background. Exact cut locations and end bases are not declared. The constructed endpoint is an intended circular DNA class before biological transformation, recovery and clone screening; it does not prove a correct experimental clone.

## Open boundaries

Full source control map, primer/template mismatch coordinates, exact terminal chemistry and source-specific off-products remain unassigned. The site-specific substitution/deletion/insertion guidelines are documented, but no target-specific designs or sequences are generated from them. A bounded source pass is not a complete independent source audit; no sequence or reaction detail is claimed confirmed absent.
