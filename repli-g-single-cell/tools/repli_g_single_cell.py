"""REPLI-g Single Cell MDA and the historical RG35 Nextera library route."""
from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, InputRole as I, MaterialKind as M,
                            ProtocolGraph, SequencingPlan, StepKind as K, Terminal)

HANDBOOK = ("QIAGEN REPLI-g Single Cell Handbook, October 2012 (supplier mirror, md5 6411c5e2): "
            "Introduction/Principle pp. 6–7 (text lines 224–315); Protocol: Amplification of "
            "Genomic DNA from Single Cells pp. 12–14 (lines 477–655)")
RG35 = ('QIAGEN <a href="https://www.qiagen.com/en-US/resources/download/Protocols/rg35-nextera-ngs-library-preparation-from-dna-cdna-amplified-with-repli-g-kits">'
        'RG35, August 2014</a>, pp. 1–4 (REPLI-g Single Cell cats. 150343/150345).')
NEXTERA_GUIDE = ('Illumina <a href="https://www.readkong.com/page/sample-preparation-guide-7498924">'
                 'Nextera DNA Sample Preparation Guide</a>, 15027987 Rev B, October 2012.')
NEXTERA_SEQUENCES = ('Illumina <a href="https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm">'
                     'Nextera transposase-adapter and PCR-primer sequences</a>.')
TITLE = "REPLI-g Single Cell — phi29 MDA and Nextera library preparation"
NOTES = "01_repli-g-single-cell.html"
SOURCE = ('QIAGEN <a href="https://www.ys-bio.cn/app/wp-content/uploads/2021/12/'
          'EN-REPLI-g-Single-Cell-Handbook.pdf">REPLI-g Single Cell Handbook '
          '(October 2012; supplier mirror)</a>, pp. 6–7 and 12–14. ' +
          RG35 + " " + NEXTERA_GUIDE + " " + NEXTERA_SEQUENCES)
AUTHORITY = HANDBOOK + "; " + RG35 + " " + NEXTERA_GUIDE + " " + NEXTERA_SEQUENCES
SUMMARY = ("Phi29 multiple-displacement amplification makes branched copies of the single-cell genome. "
           "An aliquot of that amplified DNA enters the historical RG35 Nextera workflow, "
           "which installs tagmentation handles, then adds i5/i7 indexes and the flow-cell ends by PCR.")
CAVEAT = ("INFERRED — QIAGEN does not print the REPLI-g sc primer sequence or which kit component carries it; "
          "the drawing uses the thiophosphate-modified random hexamer of the cited MDA method "
          "(Dean et al. 2002, 5′-NpNpNpNpsNpsN-3′). "
          "The Nextera workflow draws one fragment with unlike adapter ends. "
          "The initial PCR-program extension is shown as gap fill by inference. "
          "RG35 leaves the N5XX/N7XX index pair and read lengths to the user.")
SEQUENCING_ENDING = ("RG35 directs the completed library to MiSeq. The original does not choose "
                     "a read length, run mode or specific N5XX/N7XX index pair.")
FINAL_CAPTION = "Representative P5-to-P7 Nextera library with two 8-base index regions."
SEQ_PRIMERS = ()
READ_SPECS = (sp.read_spec("Sequencing output", None, "Genomic DNA from the MDA product", "include"),)


def role(name: str) -> Segment:
    return Segment(name, "[" + name + "]", placeholder=True)


def state(stage: str) -> Scene:
    """Independent molecular populations at each stage; role tokens carry no bases."""
    sc = Scene()
    if stage == "cell":
        sc.strand("genome", [role("cellular genomic DNA")], label="single-cell genome")
    elif stage == "denatured":
        sc.strand("genome", [role("denatured single-stranded genomic DNA")],
                  label="denatured genomic strands in Buffer D2/Stop Solution")
    elif stage in {"amplified", "inactivated", "aliquot", "stored"}:
        sc.strand("copies", [role("long phi29 copies of genomic tracts (>10 kb typical, 2–100 kb)"),
                             role("displaced strands and further primed branches")],
                  label="branched MDA daughter population")
        sc.strand("originals", [role("original genomic template strands")],
                  label="independent original DNA")
        sc.strand("primers", [role("residual exonuclease-resistant random hexamers")],
                  label="independent residual primer population")
        if stage == "inactivated":
            sc.note("copies", "Heat inactivation stops the polymerase; it does not change DNA identity.")
    elif stage == "control":
        sc.strand("dimer", [role("high-molecular-weight primer-dimer extension DNA")],
                  label="no-template-control product")
    elif stage == "dimer_seed":
        sc.strand("dimer", [role("intermolecular pairing of random hexamers")],
                  label="primer-dimer seed in no-template control")
    else:
        raise ValueError(stage)
    return sc


PCR_PRIMER_EXCEPTIONS = {
    "index_pcr": "RG35 adds Illumina's Nextera PCR Primer Cocktail (PPC) with the N5XX/N7XX "
                 "index primers; Illumina supplies PPC without printing its oligo sequences, so "
                 "only the index-primer families carry drawn contacts.",
}
DEAN_2002 = ('Dean et al. <a href="https://doi.org/10.1073/pnas.082089499">PNAS 99, 5261 (2002)</a>, '
             'Materials: thiophosphate-modified random hexamer 5′-NpNpNpNpsNpsN-3′')
# REPLI-g handbook p. 7 cites Dean et al. 2002 (ref. 1) for MDA but does not print the
# kit primer. The hexamer is the cited method's printed primer, so it is drawn INFERRED.
MDA_HEXAMER = Segment("random hexamer; last two linkages phosphorothioate (Dean 2002)", "NNNNNN",
                      inferred=True, note="5′-NpNpNpNpsNpsN-3′: exonuclease-resistant 3′ end")
INSERT = Segment("representative MDA-derived insert", "X" * 48, placeholder=True)
LEFT_TAG = Segment("Nextera S5 and mosaic end", nx.ADAPTOR_S5, "s5")
RIGHT_TAG = Segment("Nextera S7 and mosaic end", nx.ADAPTOR_S7, "s7")
GAP_FILLED = Construct((LEFT_TAG, INSERT,
                        Segment("copied S7 and mosaic end", nx.ME_RC + nx.S7_RC, "s7")),
                       name="gap-filled S5/S7 fragment")
INDEX_NT = 8  # Nextera DNA 15027987 Rev B, p. 39.
I5 = Segment("selected i5 index", "N" * INDEX_NT, "cbc", placeholder=True,
             feature=feature("replig_i5", "sample_index", "unknown"))
I7 = Segment("selected i7 index", "N" * INDEX_NT, "cbc", placeholder=True,
             feature=feature("replig_i7", "sample_index", "unknown"))
FINAL_LIBRARY = Construct((Segment("P5", il.P5, "p5"), I5, *GAP_FILLED,
                           I7, Segment("P7 complement", il.P7_RC, "p7")),
                          name="RG35 Nextera indexed library")
PCR_FORWARD = PCRPrimer("N5XX index primer", nx.n5xx_primer(I5.top), anneal_nt=len(nx.S5))
PCR_REVERSE = PCRPrimer("N7XX index primer", nx.n7xx_primer(I7.top), anneal_nt=len(nx.S7))


def _gapped_fragment():
    # Draw the covalent product. The staggered target segment on either
    # strand is across from a gap on the opposite strand.
    left_stagger = Segment("left staggered target", "X" * nx.TAGMENTATION_GAP, placeholder=True)
    right_stagger = Segment("right staggered target", "X" * nx.TAGMENTATION_GAP, placeholder=True)
    core = Segment("shared genomic duplex", "X" * (len(INSERT) - 2 * nx.TAGMENTATION_GAP),
                   placeholder=True)
    bottom_core = complement_segments((core,))[0]
    scene = Scene()
    scene.strand("S5 side", (LEFT_TAG, left_stagger, core))
    scene.anneal("S7 side", (RIGHT_TAG, right_stagger, bottom_core), to="S5 side",
                 pair=(bottom_core.name, core.name))
    scene.note("S5 side", "Covalently tagged ends before filling the staggered target gaps.")
    return scene


def _cleanup(graph, key, template, selection_label, title, *, kind=M.MOLECULAR):
    selection = graph.input(key + "_reagent", selection_label, M.SELECTION)
    kept = graph.product("library" if kind is M.LIBRARY else key + "_eluate",
                         title, kind, state=template.state)
    waste = graph.product(key + "_waste", "nonretained fractions", M.WASTE)
    graph.react(key, title, K.CLEANUP,
                ((template, I.TEMPLATE), (selection, I.SELECTION)), (kept, waste),
                source=RG35, changes_molecule=False)
    graph.discard(waste, "Removed with cleanup flow-through, supernatant and washes.")
    return kept


def protocol_graph() -> ProtocolGraph:
    g = ProtocolGraph("REPLI-g Single Cell", authority=AUTHORITY)
    cell = g.input("cell", "single cell in PBS (step 2; 4 µl)", M.BIOLOGICAL,
                   state=state("cell"), primary=True)
    d2 = g.input("buffer_d2", "3 µl Buffer D2 (33 µl reconstituted Buffer DLB + 3 µl 1 M DTT "
                 "per 12 reactions); 10 min at 65 °C", M.CONDITION)
    denatured = g.product("denatured_dna", "lysed, denatured single-cell genomic DNA",
                          M.MOLECULAR, state=state("denatured"))
    g.react("lyse_denature", "Lyse the cell and denature genomic DNA in Buffer D2 "
            "(steps 3–4)", K.EXTRACTION,
            ((cell, I.TEMPLATE), (d2, I.CONDITION)), (denatured,))
    stop = g.input("stop_solution", "3 µl Stop Solution (neutralization buffer); ice",
                   M.CONDITION)
    neutral = g.product("neutralized_dna", "neutralized denatured genomic DNA",
                        M.MOLECULAR, state=state("denatured"))
    g.react("neutralize", "Stop denaturation with Stop Solution; hold on ice (step 5)",
            K.QUENCHING, ((denatured, I.TEMPLATE), (stop, I.CONDITION)), (neutral,),
            changes_molecule=False)
    primers = g.input("mda_primers", "exonuclease-resistant random hexamer primers "
                      "(INFERRED from the cited Dean et al. 2002 MDA primer)",
                      M.OLIGO, inferred=True, state=Construct((MDA_HEXAMER,), name="MDA random hexamer"),
                      source=HANDBOOK + " p. 7 and ref. 1; " + DEAN_2002)
    buffer = g.input("reaction_buffer", "REPLI-g sc Reaction Buffer 29 µl + H2O sc 9 µl (Table 5)",
                     M.CONDITION)
    phi29 = g.input("phi29", "REPLI-g sc DNA Polymerase, optimized Phi 29 formulation",
                    M.CATALYST)
    amplified = g.product("mda_product", "multiple-displacement amplification product",
                          M.MOLECULAR, state=state("amplified"))
    mda_incubation = g.input("mda_incubation", "40 µl master mix (2 µl polymerase) added to 10 µl "
                             "denatured DNA; 30 °C for 8 h (steps 7–9)", M.CONDITION)
    g.react("mda", "Phi29 multiple-displacement amplification of the denatured genome", K.EXTENSION,
            ((neutral, I.TEMPLATE), (primers, I.STRUCTURAL), (buffer, I.CONDITION),
             (phi29, I.CATALYST), (mda_incubation, I.CONDITION)), (amplified,))
    heat = g.input("heat_inactivation", "65 °C for 3 min (step 10)", M.CONDITION)
    inactivated = g.product("mda_inactivated", "amplified DNA after polymerase inactivation", M.MOLECULAR, state=state("inactivated"))
    g.react("inactivate", "Inactivate REPLI-g sc DNA Polymerase",
            K.THERMAL_TREATMENT, ((amplified, I.TEMPLATE), (heat, I.CONDITION)), (inactivated,),
            changes_molecule=False)
    aliquot = g.product("library_input", "amplified dsDNA aliquot in water (RG35 step 3)",
                        M.MOLECULAR,
                        state=state("aliquot"))
    stored = g.product("stored_dna", "amplified DNA not used directly, stored (step 11)", M.MOLECULAR, state=state("stored"))
    g.react("allocate", "Store amplified DNA not used directly; dilute the RG35 aliquot in water", K.SPLIT, ((inactivated, I.TEMPLATE),), (aliquot, stored),
            changes_molecule=False)
    g.mark_terminal(Terminal(stored.id, Disposition.STORED,
                             "Physically separate portion not used directly (step 11); the handbook leaves its later use open."))

    blank = g.input("no_template_control", "parallel no-template control tube (p. 12 note)",
                    M.CONDITION)
    seed = g.product("primer_dimer_seed", "annealed primer dimer in no-template control",
                     M.MOLECULAR, state=state("dimer_seed"))
    g.react("control_primer_pair", "Primers pair in the no-template control", K.HYBRIDIZATION,
            ((primers, I.TEMPLATE), (primers, I.STRUCTURAL), (blank, I.CONDITION)), (seed,))
    dimer = g.product("primer_dimer_dna", "high-molecular-weight primer-dimer DNA in "
                      "no-template control", M.WASTE, state=state("control"))
    g.react("control_primer_dimer", "Random extension of primer dimers in the no-template "
            "control", K.EXTENSION,
            ((seed, I.TEMPLATE), (primers, I.STRUCTURAL), (buffer, I.CONDITION),
             (phi29, I.CATALYST)), (dimer,))
    g.discard(dimer, "Parallel negative-control artifact; not sampled for the sample library.")

    adapters = g.input("loaded_adapters", "Nextera transposase adapters S5/ME and S7/ME",
                       M.ADAPTER, source=NEXTERA_SEQUENCES)
    tn5 = g.input("tde1", "TDE1 tagmentation enzyme", M.CATALYST)
    td = g.input("td", "25 µl TD tagmentation buffer with 5 µl TDE1 and 50 ng DNA; 55 °C for 5 min", M.CONDITION)
    tagged = g.product("tagged", "tagmented MDA fragments with Nextera handles",
                       M.MOLECULAR, state=_gapped_fragment())
    g.react("tagment", "Tagment the amplified dsDNA aliquot",
            K.TAGMENTATION, ((aliquot, I.TEMPLATE), (adapters, I.STRUCTURAL),
                             (tn5, I.CATALYST), (td, I.CONDITION)),
            (tagged,), source=RG35 + " " + NEXTERA_GUIDE)
    purified = _cleanup(g, "minelute", tagged, "MinElute PCR Purification Kit",
                        "Purify tagmented fragments with MinElute")
    pcr_mix = g.input("npm", "Nextera PCR Master Mix (NPM)", M.CATALYST)
    cocktail = g.input("ppc", "Nextera PCR Primer Cocktail (PPC); Illumina does not print its oligo sequences",
                       M.OLIGO)
    forward = g.input("n5xx", "N5XX i5 index-primer family", M.OLIGO, source=NEXTERA_SEQUENCES, inferred=True,
                      state=Construct((Segment("P5", il.P5, "p5"), I5, Segment("S5 arm", nx.S5, "s5")),
                                      name="N5XX primer family"))
    reverse = g.input("n7xx", "N7XX i7 index-primer family", M.OLIGO, source=NEXTERA_SEQUENCES, inferred=True,
                      state=Construct((Segment("P7", il.P7, "p7"), I7, Segment("S7 arm", nx.S7, "s7")),
                                      name="N7XX primer family"))
    filled = g.product("filled", "gap-filled tagmented fragments", M.MOLECULAR,
                       state=GAP_FILLED, inferred=True)
    first_hold = ((forward, I.STRUCTURAL), (reverse, I.STRUCTURAL),
                  (cocktail, I.STRUCTURAL), (pcr_mix, I.CATALYST))
    carried = tuple((g.product("carried_" + stock.id, stock.label + " in the same PCR mixture",
                               stock.kind, state=stock.state), role) for stock, role in first_hold)
    gap_hold = g.input("gap_fill_hold", "initial PCR-program extension, 72 °C for 3 min", M.CONDITION)
    g.react("gap_fill", "INFERRED — fill the staggered gaps during the initial PCR-program extension",
            K.EXTENSION, ((purified, I.TEMPLATE), *first_hold, (gap_hold, I.CONDITION)),
            (filled, *(stock for stock, _ in carried)), source=RG35 + " " + NEXTERA_GUIDE)
    indexed = g.product("indexed", "dual-indexed Nextera library molecules", M.MOLECULAR,
                        state=FINAL_LIBRARY)
    index_cycles = g.input("index_cycles", "five PCR cycles (RG35)", M.CONDITION)
    g.react("index_pcr", "Amplify with N5XX and N7XX primers",
            K.PCR, ((filled, I.TEMPLATE), *carried, (index_cycles, I.CONDITION)),
            (indexed,), source=RG35 + " " + NEXTERA_GUIDE,
            geometry=PCRGeometry.exact(
                GAP_FILLED, PCR_FORWARD, PCR_REVERSE,
                statement="Both known 3′ primer arms bind inward on the gap-filled fragment. "
                          "RG35 leaves the index pair to the user."))
    library = _cleanup(g, "ampure", indexed, "AMPure XP beads",
                       "Purify indexed library with AMPure XP", kind=M.LIBRARY)
    g.sequence(library, SequencingPlan(library=library.state, acquisition="unspecified",
                                       limitation=SEQUENCING_ENDING))
    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), AUTHORITY)
    return g.require_publishable()


def oligos():
    return (
        oligo("MDA random hexamer (INFERRED, Dean 2002: NNNN*N*N)", (MDA_HEXAMER,)),
        oligo("Transferred Nextera arm, S5/ME", (LEFT_TAG,)),
        oligo("Transferred Nextera arm, S7/ME", (RIGHT_TAG,)),
        oligo("N5XX primer family", (Segment("P5", il.P5, "p5"), I5,
                                     Segment("S5 arm", nx.S5, "s5"))),
        oligo("N7XX primer family", (Segment("P7", il.P7, "p7"), I7,
                                     Segment("S7 arm", nx.S7, "s7"))),
    )
