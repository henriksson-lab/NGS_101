"""Liu et al. 2019 TAPS chemistry."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import seqprimers as sp
from base_conversion import BasePath
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, Terminal, DetailView, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind)



def taps_path(base: str) -> BasePath:
    """TAPS chemistry and PCR readout for one cytosine state."""
    if base in {"5mC", "5hmC"}:
        return BasePath((base, "5caC", "DHU", "T"))
    if base == "C":
        return BasePath(("C", "C"))
    raise ValueError("TAPS input must be C, 5mC or 5hmC")

TITLE = "TAPS — bisulfite-free methylation sequencing"
NOTES = "01_taps.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1038/s41587-019-0041-2">Liu et al., <i>Nature Biotechnology</i> (2019)</a>; '
          'library procedure from published Supplementary Note 7 and the authors\' accepted-manuscript Online Methods.')
SUMMARY = "TET oxidation and pyridine–borane reduction make 5mC and 5hmC read as T, while unmodified C remains C."
CAVEAT = ("INFERRED regions: Supplementary Note 7 prints only the two ligation-adapter oligos and directs the "
          "library PCR to the index primers of NEBNext Multiplex Oligos for Illumina (E7335S named as an example). "
          "The P5 end, the i7-side extension and P7 are drawn from the NEB E7335 manual's printed Universal PCR "
          "Primer and Index Primer sequences and marked inferred. Liu et al. do not report which six-base index "
          "each genomic library received, so that window stays an N6 slot for the kit's Index 1–12 family. "
          "The six-base Index 6 sequence printed in "
          "Supplementary Note 2 belongs to a synthetic validation molecule, not the genomic library.")
INDEX6 = "GCCAAT"  # Synthetic validation molecule only, not the genomic library index.

# Supplementary Note 7, "Preparation of sequencing library with KAPA Hyper kit", step 1:
# Illumina multiplexing adapters without phosphorothioate bonds, IDT HPLC-purified.
ADAPTER_TOP = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT"
ADAPTER_BOTTOM = "GATCGGAAGAGCACACGTCT"   # 5'-/5Phos/
SUPP_NOTE_7 = "Liu et al. 2019 Supplementary Note 7 (published MOESM1)"
METHODS = "Liu et al. 2019 accepted manuscript (Oxford ORA), Methods 'Whole-genome TAPS'"
NEB_LIMIT = ("Supplementary Note 7 names E7335S as an example. The NEB manual prints the Universal PCR Primer "
             "and the Index Primer common arm, which pair with the printed Y adapter. Liu et al. do not report "
             "the per-sample index.")

# NEB E7335 manual (v8.0_6/24), "NEBNext Adaptors and Primers Set 1": index primers are
# 5'-CAAGCAGAAGACGGCATACGAGAT[i7]GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC-s-T-3'.  Values are the
# printed "expected index primer sequence read" (Index 1-12); the oligo carries their reverse complement.
E7335_SET1_READS = {1: "ATCACG", 2: "CGATGT", 3: "TTAGGC", 4: "TGACCA", 5: "ACAGTG", 6: "GCCAAT",
                    7: "CAGATC", 8: "ACTTGA", 9: "GATCAG", 10: "TAGCTT", 11: "GGCTAC", 12: "CTTGTA"}
E7335_SET1_WINDOWS = {k: revcomp(v) for k, v in E7335_SET1_READS.items()}


def _stem_split() -> tuple[str, str]:
    stem = revcomp(ADAPTER_BOTTOM[:12])           # top-strand bases paired by the bottom oligo
    if not ADAPTER_TOP[:-1].endswith(stem):
        raise ValueError("TAPS adapter oligos do not form the expected forked stem")
    return ADAPTER_TOP[:-1 - len(stem)], stem


R1_FORK, R1_STEM = _stem_split()
R2_STEM, R2_FORK = ADAPTER_BOTTOM[:12], ADAPTER_BOTTOM[12:]
INSERT = Segment("TAPS-treated genomic insert", "X" * 36, placeholder=True)


def adapter_scene() -> Scene:
    """Annealed Supplementary Note 7 adapter: 12-bp stem, 3'-T, unpaired forks."""
    sc = Scene()
    sc.strand("adapter top", [Segment("Read 1 fork arm", R1_FORK, "r1"),
                              Segment("adapter stem", R1_STEM, "r1"),
                              Segment("3-prime T", ADAPTER_TOP[-1], "r1")],
              label="adapter top oligo")
    sc.anneal("adapter bottom", [Segment("adapter stem complement", R2_STEM, "r2"),
                                 Segment("Index/Read 2 fork arm", R2_FORK, "r2")],
              to="adapter top", pair=("adapter stem complement", "adapter stem"),
              label="adapter bottom oligo", mod5="p", unpaired=("Index/Read 2 fork arm",))
    sc.ligation_end("adapter top", "3-prime T", kind="cohesive", polarity="3-prime",
                    owner="adapter", text="3′-T ligation overhang")
    return sc


def ligated_scene(*, converted=False) -> Scene:
    """One insert carrying the forked adapter at both ends (before PCR adds P5/P7)."""
    top = [Segment("Read 1 fork arm", R1_FORK, "r1"), Segment("adapter stem", R1_STEM, "r1"),
           Segment("adapter 3-prime T", "T", "r1"), INSERT, Segment("insert 3-prime dA", "A"),
           Segment("adapter stem complement", R2_STEM, "r2"),
           Segment("Index/Read 2 fork arm", R2_FORK, "r2")]
    bottom = complement_segments(top)
    bottom[0] = Segment("bottom Read 1 fork arm", R1_FORK, "r1")
    bottom[-1] = Segment("bottom Index/Read 2 fork arm", R2_FORK, "r2")
    sc = Scene(); sc.strand("top", top, label="adapter-ligated molecule")
    sc.anneal("bottom", bottom, to="top", pair=("adapter stem'", "adapter stem"),
              label="adapter-ligated molecule",
              unpaired=("bottom Read 1 fork arm", "bottom Index/Read 2 fork arm"))
    sc.junction("top", "adapter 3-prime T", INSERT.name, "ligation")
    sc.junction("top", "insert 3-prime dA", "adapter stem complement", "ligation")
    if converted:
        sc.note("top", "Converted parent: DHU at susceptible modified cytosines. Insert sequence remains variable.")
        compatible = revcomp("A" + ADAPTER_BOTTOM)
        if not il.TRUSEQ_READ2.endswith(compatible):
            raise ValueError("The vendor indexed-primer 3′ arm must match the printed adapter and dA junction")
        sc.mark("top", "insert 3-prime dA", "INFERRED compatible indexed-primer footprint",
                through="Index/Read 2 fork arm")
    return sc


def library():
    lib = Construct([
        Segment("P5 (NEBNext universal primer)", il.P5[:-4], "p5", inferred=True),
        Segment("adapter top oligo / Read 1 site", ADAPTER_TOP, "r1"),
        INSERT,
        Segment("dA junction / Read 2 site start", "A"),
        Segment("adapter bottom oligo", ADAPTER_BOTTOM, "r2"),
        Segment("index-primer extension", il.INDEX1_PRIMER[len(ADAPTER_BOTTOM):], "r2", inferred=True),
        Segment("E7335 i7 index (Index 1–12; per-sample choice not reported)", "N" * 6, "cbc",
                placeholder=True, inferred=True,
                feature=feature("sample_i7", "sample_index", "unknown",
                                note="NEBNext E7335 Set 1 Index 1–12 family; Liu et al. do not report which index each library received")),
        Segment("P7 reverse complement", il.P7_RC, "p7", inferred=True),
    ], name="TAPS TruSeq-layout library")
    primers = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
    problems = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if problems: raise ValueError("invalid TAPS library: " + "; ".join(problems))
    return lib, primers


FINAL_LIBRARY, SEQ_PRIMERS = library()
FINAL_CAPTION = ("INFERRED ends: final library with the six-base E7335 i7 window. The P5 end, "
                 "i7-side extension and P7 end follow the NEB-printed Universal and Index primers.")
SEQUENCING_INTRO = ("The whole-genome Methods report paired-end 80-base reads on NextSeq 500. They do not report an index read length, so the i7 window is shown as a library feature only.")
READ_LENGTHS = {"Read 1": 80, "Read 2": 80}
READ_USES = {"Read 1": "include", "Read 2": "include"}


def protocol_graph() -> ProtocolGraph:
    g = ProtocolGraph(TITLE, authority=SUPP_NOTE_7)
    raw = g.input("genomic_dna", "100 ng genomic DNA mixed with control spike-ins",
                  MaterialKind.BIOLOGICAL, state=Scene.duplex([INSERT]), primary=True)
    spikes = g.input("spike_ins", "0.5% CpG-methylated lambda DNA; Methods also add 0.025% unmodified 2-kb control and 0.25% N5mCNN/N5hmCNN oligos",
                     MaterialKind.MOLECULAR, source=METHODS)
    covaris = g.input("sonication", "Covaris M220 sonication in EB buffer to ~200 bp", MaterialKind.CONDITION)
    sheared = g.product("sheared", "sheared genomic DNA plus spike-ins", MaterialKind.MOLECULAR,
                        state=Scene.duplex([INSERT]))
    g.react("fragment", "Sonicate to ~200 bp", StepKind.FRAGMENTATION,
            ((raw, InputRole.TEMPLATE), (spikes, InputRole.SPIKE_IN), (covaris, InputRole.CONDITION)), (sheared,))
    sizer = g.input("size_beads", "0.55X–1X AMPure XP double-sided selection", MaterialKind.SELECTION)
    sized = g.product("sized", "200–400 bp fragments", MaterialKind.MOLECULAR, state=Scene.duplex([INSERT]))
    off_size = g.product("off_size", "fragments outside 200–400 bp", MaterialKind.WASTE)
    g.react("size_select", "Select 200–400 bp fragments", StepKind.SELECTION,
            ((sheared, InputRole.TEMPLATE), (sizer, InputRole.SELECTION)), (sized, off_size))
    g.discard(off_size, "removed by double-sided AMPure XP selection")

    tailed = repair_and_dA_tail(Construct([INSERT]))
    er = g.input("end_repair_enzymes", "KAPA Hyper Prep Kit (KK8504) end-repair and A-tailing module",
                 MaterialKind.CATALYST)
    tailed_m = g.product("da_tailed_dna", "end-repaired, 5′-phosphorylated, 3′-dA-tailed DNA",
                         MaterialKind.MOLECULAR, state=dA_tailed_scene(tailed))
    g.react("end_repair_and_tailing", "End-repair and add 3′ dA", StepKind.TAILING,
            ((sized, InputRole.TEMPLATE), (er, InputRole.CATALYST)), (tailed_m,))
    adapter = g.input("truseq_adapter", "15 µM annealed Illumina multiplexing adapter, no phosphorothioates (IDT, HPLC)",
                      MaterialKind.ADAPTER, state=adapter_scene())
    ligase = g.input("dna_ligase", "KAPA Hyper Prep ligation module; ligation extended to 30 min", MaterialKind.CATALYST)
    ligated = g.product("ligated_library", "adapter-ligated DNA (forked ends)", MaterialKind.MOLECULAR,
                        state=ligated_scene())
    g.react("adapter_ligation", "Ligate the forked multiplexing adapter", StepKind.LIGATION,
            ((tailed_m, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
            (ligated,), geometry=AdapterLigationGeometry.known(
                "cohesive", tailed_m.state, adapter.state,
                statement="Supplementary Note 7 prints both adapter oligos; their annealed 12-bp stem leaves a 3′-T that pairs with the insert 3′-dA."))
    lig_beads = g.input("post_ligation_cleanup", "KAPA post-ligation bead clean-up; elute in 20 µl water",
                        MaterialKind.SELECTION)
    ligated_clean = g.product("ligated_clean", "purified adapter-ligated DNA", MaterialKind.MOLECULAR,
                              state=ligated.state)
    lig_waste = g.product("ligation_waste", "free adapter and ligation reagents", MaterialKind.WASTE)
    g.react("post_ligation_cleanup_step", "Clean up the ligation", StepKind.CLEANUP,
            ((ligated, InputRole.TEMPLATE), (lig_beads, InputRole.SELECTION)), (ligated_clean, lig_waste))
    g.discard(lig_waste, "removed by the kit's post-ligation bead clean-up")

    oxidized_clean = ligated_clean
    oxidation_targets = []
    oxidized_scene = ligated_scene()
    oxidized_scene.note("top", "Insert after oxidation: 5mC and 5hmC become 5caC. Unmodified C remains C.")
    for round_number in (1, 2):
        prefix = f"oxidation_{round_number}"
        tet = g.input(f"{prefix}_tet", "4 µM mTet1CD, Fe(II), α-KG, ascorbate, ATP and DTT; 37 °C, 80 min",
                      MaterialKind.CATALYST)
        oxidized = g.product(f"{prefix}_product", "Adapter-ligated DNA with oxidized bases",
                             MaterialKind.MOLECULAR, state=oxidized_scene)
        g.react(prefix, f"Oxidize 5mC/5hmC to 5caC, round {round_number}",
                StepKind.CHEMICAL_CONVERSION,
                ((oxidized_clean, InputRole.TEMPLATE), (tet, InputRole.CATALYST)), (oxidized,))
        proteinase = g.input(f"{prefix}_proteinase", "0.8 U proteinase K, 50 °C, 1 h",
                             MaterialKind.CATALYST)
        treated = g.product(f"{prefix}_treated", "DNA preparation after proteinase treatment",
                            MaterialKind.MOLECULAR, state=oxidized.state)
        g.react(f"{prefix}_deproteinate", "Treat the oxidation mixture with proteinase K",
                StepKind.DEPROTEINIZATION,
                ((oxidized, InputRole.TEMPLATE), (proteinase, InputRole.CATALYST)), (treated,))
        column = g.input(f"{prefix}_column", "Bio-Spin P-30 gel column", MaterialKind.SELECTION)
        column_recovered = g.product(f"{prefix}_column_recovered", "DNA recovered from the P-30 column",
                                     MaterialKind.MOLECULAR, state=treated.state)
        column_waste = g.product(f"{prefix}_column_waste", "Excluded column fraction", MaterialKind.WASTE)
        g.react(f"{prefix}_column_cleanup", "Recover DNA through the P-30 column", StepKind.CLEANUP,
                ((treated, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (column_recovered, column_waste), changes_molecule=False)
        g.discard(column_waste, "Excluded column fraction; exact composition remains open.")
        cleanup = g.input(f"{prefix}_supplies", "1.8× AMPure XP beads; elute 35 µL", MaterialKind.SELECTION)
        oxidized_clean = g.product(f"{prefix}_purified", "Recovered DNA after column and bead cleanup",
                                   MaterialKind.MOLECULAR, state=treated.state)
        waste = g.product(f"{prefix}_waste", "Excluded bead cleanup fractions",
                          MaterialKind.WASTE)
        g.react(f"{prefix}_cleanup", "Recover column eluate with AMPure XP beads",
                StepKind.CLEANUP,
                ((column_recovered, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)),
                (oxidized_clean, waste))
        g.discard(waste, "Excluded cleanup fractions; exact composition and recovery open.")
        oxidation_targets.extend((f"{prefix}_tet", prefix, f"{prefix}_proteinase",
                                  f"{prefix}_deproteinate", f"{prefix}_column", f"{prefix}_column_cleanup",
                                  f"{prefix}_supplies", f"{prefix}_cleanup"))

    borane = g.input("pyridine_borane", "1 M pyridine borane, 600 mM sodium acetate pH 4.3; 37 °C 16 h, 850 rpm",
                     MaterialKind.CONDITION)
    reduced = g.product("converted_library", "DHU-containing adapter-ligated DNA", MaterialKind.MOLECULAR,
                        state=ligated_scene(converted=True))
    g.react("pyridine_borane_reduction", "Reduce 5caC to DHU with pyridine borane", StepKind.CHEMICAL_CONVERSION,
            ((oxidized_clean, InputRole.TEMPLATE), (borane, InputRole.CONDITION)), (reduced,))
    zymo = g.input("zymo_cleanup", "Zymo-Spin IC column with PB buffer", MaterialKind.SELECTION)
    reduced_clean = g.product("converted_clean", "purified TAPS-converted DNA", MaterialKind.MOLECULAR,
                              state=ligated_scene(converted=True))
    red_waste = g.product("reduction_waste", "pyridine borane and acetate buffer", MaterialKind.WASTE)
    g.react("reduction_cleanup", "Purify converted DNA", StepKind.CLEANUP,
            ((reduced, InputRole.TEMPLATE), (zymo, InputRole.SELECTION)), (reduced_clean, red_waste))
    g.discard(red_waste, "removed by spin-column purification")

    index_feature = next(part.feature for part in FINAL_LIBRARY if part.feature)
    forward_state = Construct([Segment("NEBNext universal", il.NEBNEXT_UNIVERSAL_PRIMER, inferred=True)])
    reverse_state = Construct([
        Segment("P7 arm", il.P7, inferred=True),
        Segment("E7335 Index 1–12 window", "N" * 6, "cbc", placeholder=True,
                inferred=True, feature=index_feature),
        Segment("Common index-primer arm", il.TRUSEQ_READ2, inferred=True),
    ])
    fwd = g.input("library_forward_primer", "NEBNext Universal PCR Primer (NEB-printed; kit named by the study)",
                  MaterialKind.OLIGO, state=forward_state, inferred=True)
    rev = g.input("library_reverse_primer", "NEBNext E7335 Index Primer (Index 1–12; study does not report which)",
                  MaterialKind.OLIGO, state=reverse_state, inferred=True)
    pcr_source = "Published Supplementary Information, TAPS protocol, library amplification"
    mix = g.input("pcr_ready_mix", "KAPA HiFi HotStart Uracil+ ReadyMix (KK2801)",
                  MaterialKind.MOLECULAR, source=pcr_source)
    pol = g.product("pcr_polymerase", "Uracil-tolerant polymerase in the ReadyMix",
                    MaterialKind.CATALYST)
    nt = g.product("pcr_nucleotides", "Nucleotides in the same ReadyMix",
                   MaterialKind.MOLECULAR)
    g.react("describe_ready_mix", "Identify polymerase and nucleotide components of the ReadyMix",
            StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (pol, nt),
            changes_molecule=False, source=pcr_source)
    template = Construct(reduced_clean.state.strands["top"].segs,
                         name="Representative denatured TAPS-converted strand")
    native_view = Scene()
    native_view.strand("selected converted strand", list(template), label=template.name)
    selected = g.product("denatured_pcr_strand", template.name, MaterialKind.MOLECULAR,
                         state=native_view, chemical_state=template, inferred=True)
    opposite = g.product("opposite_pcr_strand", "Other converted template strand",
                         MaterialKind.MOLECULAR, inferred=True)
    heat = g.input("pcr_denaturation", "Denaturation in the prescribed KAPA PCR program",
                   MaterialKind.CONDITION, source=pcr_source)
    g.react("pcr_denature", "Denature purified TAPS DNA within the library PCR",
            StepKind.STRAND_SEPARATION, ((reduced_clean, InputRole.TEMPLATE),(heat, InputRole.CONDITION)),
            (selected, opposite), source=pcr_source)
    g.mark_terminal(Terminal(opposite.id, Disposition.UNRESOLVED,
                             "Still in the same PCR. The graph follows one representative lineage."))
    contact = PrimerExtension(
        template, reverse_state, 1 + len(ADAPTER_BOTTOM),
        "The NEB-printed index primer common arm pairs across the printed short adapter and adjacent insert dA.")
    first_copy = contact.product("Representative E7335-initiated first copy")
    first_view = Scene()
    first_view.strand("first copy", list(first_copy), label=first_copy.name)
    copied = g.product("taps_first_copy", first_copy.name, MaterialKind.MOLECULAR,
                       state=first_view, chemical_state=first_copy, inferred=True)
    g.react("pcr_first_copy", "INFERRED within PCR — extend the NEBNext index primer",
            StepKind.EXTENSION, ((selected, InputRole.TEMPLATE),(rev, InputRole.STRUCTURAL),
                                 (pol, InputRole.CATALYST),(nt, InputRole.STRUCTURAL)),
            (copied,), source=pcr_source, geometry=contact)
    second = PrimerExtension(
        first_copy, forward_state, len(ADAPTER_TOP),
        "The NEB-printed Universal PCR Primer binds the complement of the printed long adapter.")
    complete = second.product("Representative paired-founder library strand")
    pair = Scene()
    pair.strand("second copy", list(complete))
    pair.anneal("first copy", list(first_copy), to="second copy",
                pair=(first_copy.segments[0].name, complete.segments[-1].name))
    founded = g.product("taps_paired_copy", complete.name, MaterialKind.MOLECULAR,
                        state=pair, chemical_state=complete, inferred=True)
    g.react("pcr_second_copy", "INFERRED within PCR — copy from the complementary long-adapter site",
            StepKind.EXTENSION, ((copied, InputRole.TEMPLATE),(fwd, InputRole.STRUCTURAL),
                                 (pol, InputRole.CATALYST),(nt, InputRole.STRUCTURAL)),
            (founded,), source=pcr_source, geometry=second)
    g.declare_reviewed_scope(("pcr_denature", "pcr_first_copy", "pcr_second_copy", heat.id, selected.id,
                              copied.id, founded.id), pcr_source)
    amplified = g.product("amplified", "Amplified library (DHU copied as T)", MaterialKind.MOLECULAR,
                          state=complete, inferred=True)
    g.react("library_pcr", "INFERRED — continue the 5-cycle PCR with the NEBNext primers",
            StepKind.PCR,
            ((founded, InputRole.TEMPLATE),(fwd, InputRole.STRUCTURAL),(rev, InputRole.STRUCTURAL),
             (pol, InputRole.CATALYST),(nt, InputRole.STRUCTURAL)), (amplified,),
            geometry=PCRGeometry.exact(
                complete, PCRPrimer("NEBNext universal", forward_state.top(), len(ADAPTER_TOP), inferred=True),
                PCRPrimer("E7335 Set 1 primer", reverse_state.top(), len(il.TRUSEQ_READ2), inferred=True),
                statement=NEB_LIMIT), relations=(MolecularRelation.PCR_PRODUCT,))
    final_beads = g.input("final_cleanup", "1X AMPure XP", MaterialKind.SELECTION)
    if "".join(part.top for part in amplified.state if not part.placeholder) != "".join(
            part.top for part in FINAL_LIBRARY if not part.placeholder):
        raise ValueError("The TAPS readout must retain the fixed primer and junction bases after PCR")
    final = g.product("taps_library", "amplified TAPS sequencing library", MaterialKind.LIBRARY,
                      state=FINAL_LIBRARY)
    pcr_waste = g.product("pcr_waste", "primers, nucleotides and polymerase", MaterialKind.WASTE)
    g.react("final_cleanup_step", "Purify the library", StepKind.CLEANUP,
            ((amplified, InputRole.TEMPLATE), (final_beads, InputRole.SELECTION)), (final, pcr_waste))
    g.discard(pcr_waste, "removed by 1X AMPure XP purification")
    qc_source = 'Published Supplementary Note 7, Library amplification, step 2'
    analytical = g.product("final_library_qc", "Analytical material for final library quality and purity assessment",
                           MaterialKind.QC, state=final.state)
    sequencing_stock = g.product("sequencing_stock", "Amplified TAPS library retained for sequencing",
                                 MaterialKind.LIBRARY, state=final.state)
    g.react("allocate_final_qc", "Reserve analytical material from the cleaned library",
            StepKind.SPLIT, ((final, InputRole.TEMPLATE),), (analytical, sequencing_stock),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(analytical.id, Disposition.QC, "The supplement gives 2% agarose as an example QC assay."))
    g.declare_reviewed_scope(("allocate_final_qc", "sequencing_stock"), qc_source)
    acquisition_source = "Liu et al., Oxford ORA accepted manuscript, Methods, Whole-genome TAPS"
    phix = g.input("phix_control", "PhiX sequencing control library",
                   MaterialKind.LIBRARY, source=acquisition_source)
    loaded = g.product("nextseq_pool", "TAPS library with the PhiX sequencing control",
                       MaterialKind.LIBRARY, state=sequencing_stock.state)
    g.react("pool_with_phix", "Add the PhiX sequencing control to the retained library",
            StepKind.POOL, ((sequencing_stock, InputRole.TEMPLATE), (phix, InputRole.TEMPLATE)),
            (loaded,), changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((phix.id, "pool_with_phix", loaded.id), acquisition_source)
    instrument = g.input("nextseq", "Illumina NextSeq 500, High Output kit",
                         MaterialKind.CONDITION, source=acquisition_source)
    flowcell = g.product("loaded_library", "Whole-genome TAPS and PhiX pool on the NextSeq",
                         MaterialKind.LIBRARY, state=loaded.state)
    g.react("load_nextseq", "Load the retained library and PhiX pool",
            StepKind.GENERIC, ((loaded, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
            (flowcell,), changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((instrument.id, "load_nextseq", flowcell.id), acquisition_source)
    g.sequence(flowcell, SequencingPlan(
        flowcell.state, tuple(SEQ_PRIMERS), ("Read 1", "Read 2"),
        read_lengths=READ_LENGTHS, read_uses=READ_USES,
        unassigned_roles=("Index 1 (i7)",)))
    g.annotate(SourceDiscrepancy(
        "end_repair_and_tailing", "Library-prep kit name",
        (SourceClaim("Accepted manuscript Methods, 'Whole-genome TAPS'",
                     "End-repair/A-tailing and ligation of Illumina Multiplexing adapters were prepared with the KAPA HyperPlus kit."),
         SourceClaim("Published Supplementary Note 7, Reagents and 'Preparation of sequencing library with KAPA Hyper kit'",
                     "Lists the KAPA Hyper Prep Kit (KK8504) and uses it for end-repair, A-tailing and ligation after Covaris sonication.")),
        "The graph labels the module KAPA Hyper Prep KK8504 and models sonication, not enzymatic fragmentation.",
        "Supplementary Note 7 is the published step-by-step protocol, and both sources fragment by Covaris sonication.",
        "The typeset published Methods were not inspected, so whether the published article repeats 'HyperPlus' is unverified; "
        "the end-repair, A-tailing and ligation reagent formulations of the two kits were not compared."))
    g.declare_reviewed_scope([
        "genomic_dna", "spike_ins", "sonication", "fragment", "size_beads", "size_select",
        "end_repair_enzymes", "end_repair_and_tailing", "truseq_adapter", "dna_ligase",
        "adapter_ligation", "post_ligation_cleanup", "post_ligation_cleanup_step",
        *oxidation_targets, "pyridine_borane",
        "pyridine_borane_reduction", "zymo_cleanup", "reduction_cleanup",
        "library_forward_primer", "library_reverse_primer", "pcr_ready_mix", "describe_ready_mix", "library_pcr",
        "final_cleanup", "final_cleanup_step", "taps_library"], SUPP_NOTE_7)
    return g.require_publishable()
