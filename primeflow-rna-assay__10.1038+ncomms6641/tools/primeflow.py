"""PrimeFlow RNA adjacent-probe branched-DNA signal-amplification architecture."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from branched_dna import BranchModel
from chemdraw import MolecularState, Scene, Segment, Workflow, revcomp

TITLE = "PrimeFlow RNA Assay"
NOTES = "01_primeflow-rna.html"
SOURCE = ('Commercial protocol: <a href="https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0019788_PrimeFlowRNAAssay_UG.pdf">'
          'Thermo Fisher MAN0019788 Rev B.0</a>; defining flow-RNA application: '
          '<a href="https://doi.org/10.1038/ncomms6641">Porichis et al. (2014)</a>.')
SUMMARY = "Adjacent target-probe pairs detect RNA inside fixed, permeabilized suspension cells; a branched-DNA tree amplifies fluorescence for single-cell flow cytometry, optionally alongside antibody staining."
MODEL = BranchModel(20, 40, labels_per_tree=400)
TREE_MULTIPLICITY_SOURCE = ("The 2022 user guide (p.5) states only that a complete tree has "
                            "400 label-probe binding sites; it gives no amplifier-per-"
                            "preamplifier or label-per-amplifier split, so none is modelled.")
PREPARATION_CAPTION = ("The 2022 guide (Day 1 steps 4–19) fixes surface-stained cells in Fixation Buffer 1 "
                       "(30 min, 2–8 °C), permeabilizes them with RNase inhibitors, allows "
                       "intracellular antibody staining, then fixes again in Fixation Buffer 2 "
                       "(60 min, room temperature) before washes. Porichis et al. (2014, Methods) "
                       "likewise fixed, permeabilized with cold methanol and fixed a second time, "
                       "so RNA fluorescence can be combined with immunophenotyping.")
TARGET_CAPTION = ("A gene-specific set contains 20–40 adjacent probe pairs (2022 guide). Preamplifier "
                  "molecules hybridize only when both halves of a pair have bound. Target probes "
                  "are diluted 1:20 and hybridized for 2 h at 40 °C, then washed (guide and "
                  "Porichis et al. Methods). Porichis et al. disclose the target regions used in "
                  "their sets, but not the universal tails or amplification-tree oligos.")
SEQUENCE_BOUNDARY = ("Porichis et al. Supplementary Table 1 gives labelled probe-binding "
                     "intervals and sequences. The two displayed strings are antisense to "
                     "the matching IL21 reference RNA and support the inferred binding arms. "
                     "The manufactured probes' universal tails, "
                     "including their lengths and docking bases, and the preamplifier, "
                     "amplifier and label-probe sequences are not given in the reviewed "
                     "table or 2022 vendor guide. Linked ViewRNA sources remain under review. "
                     "Porichis et al. (2014, Methods and Results) report three available fluorochrome "
                     "probe sets (Alexa 488, 647 and 750); the model follows the later "
                     "PrimeFlow user guide (2022, probe-type table), which lists four "
                     "types (1, 4, 6 and 10). This is a product-version difference, not "
                     "evidence that the 2014 experiment used Type 10. "
                     "The 2022 guide's product description (p.5) reports three amplification "
                     "structures for up to four targets. Its assay guidelines (p.9) list four "
                     "probe types (1, 4, 6 and 10), each with its own dye. The guide leaves the "
                     "mapping from structure to dye open. It states 400 label-probe "
                     "sites per complete tree but not how they divide between amplifiers and "
                     "label probes; step 3 therefore models only the total and draws "
                     "representative arms without per-level counts.")
DETECTION_CAPTION = ("PreAmp Mix and Amp Mix are each hybridized for 1.5 h at 40 °C with washes "
                     "between, then label probes (1:100) for 1 h at 40 °C (guide Day 2; Porichis "
                     "et al. Methods). Type 1 (Alexa Fluor 647), Type 4 (488), Type 6 (750) and "
                     "Type 10 (568) label probes allow up to four RNA targets before standard "
                     "flow-cytometric compensation and analysis.")
READOUT = "PrimeFlow produces per-cell fluorescence measured by a flow cytometer, not a sequencing library. There are therefore no sequencing adapters, indices, sequencing-primer sites or base-call reads."

# Porichis et al. Supplementary Table 1, rows labelled human IL-2, 2–24 and
# 25–52. Its printed accession NM_021803 is assigned to IL21 in RefSeq.
# Both strings are antisense to adjacent regions of NM_021803.4.
TABLE_PROBE_2_24 = "CCTTGGTCTCGTTTTCACTTCAG"
TABLE_PROBE_25_52 = "TCTCATAAGTACCAACAGTAGAGCTAGA"


def target_hybridization() -> Workflow:
    target_parts = (
        Segment("IL21 NM_021803.4 positions 11–33", revcomp(TABLE_PROBE_2_24).replace("T", "U"), "me"),
        Segment("IL21 NM_021803.4 positions 34–61", revcomp(TABLE_PROBE_25_52).replace("T", "U"), "me"),
    )
    left_arm = Segment("left binding region from the table", TABLE_PROBE_2_24,
                       "r1", inferred=True)
    right_arm = Segment("right binding region from the table", TABLE_PROBE_25_52,
                        "r2", inferred=True)
    left_tail = Segment("left probe tail", "[unresolved tail]", placeholder=True)
    right_tail = Segment("right probe tail", "[unresolved tail]", placeholder=True)
    left_parts = (left_tail, left_arm)
    right_parts = (right_arm, right_tail)
    free = Scene()
    free.strand("target", target_parts, label="RefSeq IL21 target window")
    free.strand("left", left_parts, label="Left probe region")
    free.strand("right", right_parts, label="Right probe region")
    bound = Scene()
    bound.strand("target", target_parts, label="RefSeq IL21 target window")
    bound.anneal("left", left_parts, to="target",
                 pair=(left_arm.name, target_parts[0].name), above=True,
                 unpaired=(left_tail.name,), label="Left probe region")
    bound.anneal("right", right_parts, to="target",
                 pair=(right_arm.name, target_parts[1].name), above=True,
                 unpaired=(right_tail.name,), label="Right probe region")
    workflow = Workflow(MolecularState("IL21 RNA and separate probe regions", tuple(free.rows())),
                        track_graph=False)
    workflow.react("INFERRED — pair complementary probe arms on the two table intervals",
                   bound.rows(), name="Adjacent source-table probe pair",
                   note="Both printed sequences are complementary to adjacent IL21 regions. "
                        "Their use as the binding arms is inferred from this orientation. "
                        "The full commercial probe sequences and tails remain open.")
    return workflow
