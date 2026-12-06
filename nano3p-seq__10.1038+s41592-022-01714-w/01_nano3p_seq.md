# Nano3P-seq — research notes

Defining source: Begik *et al.*, [10.1038/s41592-022-01714-w](https://doi.org/10.1038/s41592-022-01714-w).

## Evidence used

- 🟢 Nano3P-seq is Nanopore 3′-end-capture cDNA sequencing and accepts total, ribodepleted or poly(A)-selected RNA.
- 🟢 Template switching captures RNA-derived molecules from the native 3′ end without RNA-adapter ligation and without PCR amplification.
- 🟢 Long reads support simultaneous abundance, tail-length and tail-composition analysis for polyadenylated and non-polyadenylated RNAs.
- 🟢 The Methods print the complete blocked `R_RNA`, 5′-phosphorylated
  `D_DNA`, and `CompA_DNA` oligos. TGIRT template-switches from the preannealed
  RNA/DNA starter duplex directly onto the native RNA 3′ end.
- 🟢 After RNA digestion, `CompA_DNA` is annealed to the cDNA handle before
  ligation of Oxford Nanopore Adapter Mix (AMX) from SQK-DCS109. The published
  Supplementary Protocol section 5 (extracted lines 294–322) explicitly says
  this annealing produces a double-stranded cDNA end with an **A overhang**.
- 🟢 The published Supplementary Protocol (MOESM1, oligo table at extracted lines
  99–122) independently prints the three custom oligos, and its preannealing
  instructions follow immediately. Supplementary Software (MOESM4 ZIP, `README.md`
  lines 209–216) supplies custom front/end primer recognition sequences for tail
  analysis; these are analysis parameters, not an established AMX motor-adapter sequence.
- 🟡 The published CompA A overhang and the historical same-kit guide support
  an inferred compatible 3′ dT at the AMX junction. The exact AMX body and
  other strand's ligation geometry remain unresolved.

## Protocol boundary

This is distinct from Oxford Nanopore Direct RNA Sequencing: Nano3P-seq sequences cDNA produced from the RNA 3′ end.

## Bounded curation round 4 (2026-10-16)

Inspected: Published PMC9834059 JATS241–243, Nano3P-seq library preparation.

Added RNase Cocktail digestion (37°C/10min) and 0.8xAMPure cleanup before CompA annealing. Kept RNA-fragment recovery unresolved; confirmed modified starter/CompA oligos in Methods and PCR-free AMX finish.

Deferred: Supplementary step-by-step protocol and kit-specific motor-adapter end geometry, explicit reagent release and final WSB purification. This pass does not establish a complete source review or publication-wide absence.

## Native graph migration (2026-10-18, batch02)

Inspected: Published PMC9834059 JATS Methods241–243; published supplementary protocol MOESM1 oligo table86–125 and first Nano3P workflow235–355. Mandatory whole-bundle scraper reviewed; source oligos/modifications verified directly.

Native graph preserves modified RNA/DNA starter annealing, physical capture N, actual ss-cDNA and distinct RNA populations. RNase digestion precedes source recovery, followed by exact CompA annealing with its published cDNA-side A overhang and unavailable AMX-side ligation geometry. Source article94°C annealing/100µL ligation selected, with supplement90°C/50µL recipe kept as a distinct published condition. Final WSB recovery and historical SQK-DCS109/R9.4.1 motor boundary retained; comparator dd-cDNA and current ONT recipes are not substituted.

Deferred: Kit-specific AMX sequence/ligating-end/motor geometry and full molecular ligation proof; original historical kit guide not newly inspected. This capped pass does not establish publication-wide absence or complete molecular proof.

## Bounded AMX junction review — 2026-12-03

The published Methods name SQK-DCS109 AMX, and Supplementary Protocol
section 5 identifies the CompA-derived 3′ A end used for its ligation.
ONT's historical same-kit Direct cDNA Sequencing revision
DCS_9090_v109_revL_14Aug2019, pp. 4–5, couples the Adapter Mix to dA-tailed
cDNA. The compatible single 3′ dT on the AMX strand is inferred from this
reaction. The model pairs it with CompA's terminal A and marks the inferred
bond to the phosphorylated D_DNA-derived cDNA strand. The proprietary
adapter body and opposite-strand connection remain unresolved.
[Original Methods](https://doi.org/10.1038/s41592-022-01714-w)
[ONT same-kit protocol, ligation page](https://content.protocols.io/files/c2egbafcf.pdf#page=5)

The located direct sequencing revision has a different identity from
the cited DCB_9091_v109_revC_04Feb2019 native-barcoding original, which
remains unverified. Only the matching kit adaptor/end reasoning is used.
The publication's selected reaction and alternate supplement conditions
remain separate. No sequencing reads were sampled.


The selected AMX-ligated cDNA view retains the CompA end context through
the WSB bead cleanup and loading with sequencing buffer and beads.
The article identifies R9.4.1 flow cells, with either Flongle or MinION
as the acquisition context. The precise motor composition remains open.
