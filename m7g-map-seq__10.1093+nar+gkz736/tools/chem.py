"""Private m7G-MaP-seq human small-RNA library fragment."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Scene, Segment, revcomp
from pcr import PCRGeometry
from protocol_graph import InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan, StepKind as S
from protocol_handoff import declare_input_origin
from protocol_model import role

ARTICLE = "https://doi.org/10.1093/nar/gkz736"
MANUAL = "NEBNext Multiplex Small RNA Library Prep manual, E7300/E7580/E7560/E7330, revision 9.0, July 2025"
THREE = "AGATCGGAAGAGCACACGTCT"
RT = "AGACGTGTGCTCTTCCGATCT"
FIVE = "GUUCAGAGUUCUACAGUCCGACGAUC"


def single(name, parts, **mods):
    sc = Scene()
    sc.strand(name, parts, **mods)
    return sc


def rna_with_three():
    return single("RNA with 3′ adaptor", [role("treated human small RNA"),
                                         Segment("3′ adaptor", THREE, inferred=True)],
                  mod3="amine block")


def primer_site():
    if revcomp(RT) != THREE:
        raise ValueError("The vendor RT primer must complement the entire 3′ adaptor body")
    sc = rna_with_three()
    sc.anneal("kit RT primer", [Segment("RT primer", RT, inferred=True)],
              to="RNA with 3′ adaptor", pair=("RT primer", "3′ adaptor"))
    return sc


def protocol_graph():
    g = ProtocolGraph("m7G-MaP-seq — private human small-RNA component", authority=ARTICLE)
    treated = g.input("treated_rna", "Recovered treated human total RNA for the small-RNA library",
                      K.MOLECULAR, primary=True, source=ARTICLE)
    declare_input_origin(g, treated, stage="RNA following article's reduction and recovery",
                         source=ARTICLE, limitation="Upstream treatment outside this library projection.",
                         title="Enroth et al. published m7G-MaP-seq", url=ARTICLE)

    sc = single("RNA substrate", [role("representative human small RNA")], mod3="OH")
    sc.ligation_end("RNA substrate", "representative human small RNA",
                    kind="single-strand", polarity="3-prime", owner="substrate")
    sc.strand("3′ kit adaptor", [Segment("3′ kit adaptor", THREE, inferred=True)],
              mod5="rApp", mod3="amine block")
    sc.ligation_end("3′ kit adaptor", "3′ kit adaptor",
                    kind="single-strand", polarity="5-prime", owner="adapter")
    adapter3 = g.input("adapter3", "Compatible kit 3′ ligation adaptor",
                       K.ADAPTER, state=single("3′ adapter", [Segment("body", THREE)],
                                               mod5="rApp", mod3="amine block"),
                       inferred=True, source=MANUAL)
    ligase3 = g.input("ligase3", "Kit 3′ ligation enzyme mix", K.CATALYST, source=MANUAL)
    ligated = g.product("ligated3", "Representative small RNA bearing the 3′ adaptor",
                        K.MOLECULAR, state=rna_with_three())
    g.react("ligate3", "INFERRED — attach the compatible 3′ adaptor",
            S.LIGATION, ((treated, R.TEMPLATE), (adapter3, R.STRUCTURAL), (ligase3, R.CATALYST)),
            (ligated,), geometry=AdapterLigationGeometry.known(
                "single-strand", sc, statement="Conditional ends from the named kit family.")
            )

    primer = g.input("rt_primer", "Compatible kit RT primer", K.OLIGO,
                     state=single("RT primer", [Segment("body", RT)]),
                     inferred=True, source=MANUAL)
    annealed = g.product("annealed", "RT primer annealed to the 3′ adaptor", K.MOLECULAR,
                         state=primer_site())
    g.react("anneal_rt", "INFERRED — anneal the RT primer to the 3′ adaptor",
            S.HYBRIDIZATION, ((ligated, R.TEMPLATE), (primer, R.STRUCTURAL)), (annealed,))

    adapter5 = g.input("adapter5", "Compatible kit 5′ RNA adaptor", K.ADAPTER,
                       state=single("5′ adapter", [Segment("RNA body", FIVE)]),
                       inferred=True, source=MANUAL)
    ligase5 = g.input("ligase5", "Kit 5′ ligation enzyme mix", K.CATALYST, source=MANUAL)
    twice = g.product("ligated5", "RNA bearing both kit adapters", K.MOLECULAR)
    g.react("ligate5", "INFERRED — attach the kit 5′ RNA adaptor after RT-primer annealing",
            S.LIGATION, ((annealed, R.TEMPLATE), (adapter5, R.STRUCTURAL), (ligase5, R.CATALYST)),
            (twice,), geometry=AdapterLigationGeometry(
                "unavailable", "unavailable", (),
                "Conditional 5′ RNA-ligation class; full occupied substrate not assigned."))
    polymerase = g.input("rt", "Kit reverse transcriptase", K.CATALYST, source=MANUAL)
    cdna_scene = single("representative cDNA", [Segment("RT primer-derived DNA", RT, inferred=True),
                        role("human RNA-derived cDNA; base-call outcome unassigned"),
                        Segment("copied 5′ adaptor", revcomp(FIVE.replace("U", "T")), inferred=True)])
    cdna = g.product("cdna", "First-strand cDNA", K.MOLECULAR, state=cdna_scene)
    g.react("reverse_transcribe", "INFERRED — extend the pre-annealed RT primer",
            S.REVERSE_TRANSCRIPTION, ((twice, R.TEMPLATE), (twice, R.SELF_PRIMER),
                                      (polymerase, R.CATALYST)), (cdna,))
    fw = g.input("forward", "Kit forward primer family", K.OLIGO, source=MANUAL)
    rv = g.input("reverse", "Kit reverse-index primer family", K.OLIGO, source=MANUAL)
    mix = g.input("pcr_mix", "Kit PCR mix", K.CATALYST, source=MANUAL)
    lib = g.product("amplified", "Kit-amplified small-RNA library", K.LIBRARY)
    g.react("pcr", "INFERRED — amplify library using the kit index primer family", S.PCR,
            ((cdna, R.TEMPLATE), (fw, R.STRUCTURAL), (rv, R.STRUCTURAL), (mix, R.CATALYST)),
            (lib,), geometry=PCRGeometry.unavailable(
                cdna.state, reason="Exact historical kit revision, primer assignment and occupied PCR geometry remain open."))
    other_libraries = g.input("other_libraries", "Other independently prepared sample libraries",
                              K.LIBRARY, source=ARTICLE)
    pooled = g.product("pooled", "Pooled small-RNA libraries", K.LIBRARY)
    g.react("pool", "Pool sample libraries before the reported gel selection", S.POOL,
            ((lib, R.TEMPLATE), (other_libraries, R.TEMPLATE)), (pooled,))
    gel = g.input("gel", "Published E-Gel SizeSelect 2% fractionation",
                  K.SELECTION, source=ARTICLE)
    kept = g.product("gel_selected", "Selected human small-RNA pool", K.LIBRARY)
    removed = g.product("gel_removed", "Library material outside the recovered gel fraction", K.WASTE)
    g.react("gel_select", "Select the reported small-RNA library size range", S.SELECTION,
            ((pooled, R.TEMPLATE), (gel, R.SELECTION)), (kept, removed))
    g.discard(removed, "Physical band selection; class-specific exclusions not quantified")
    ethanol = g.input("ethanol", "Reported ethanol precipitation treatment", K.SELECTION, source=ARTICLE)
    recovered = g.product("library", "Recovered human small-RNA sequencing pool", K.LIBRARY)
    wash = g.product("ethanol_removed", "Ethanol precipitation workup fractions", K.WASTE)
    g.react("ethanol_recover", "Recover the selected library by ethanol precipitation", S.CLEANUP,
            ((kept, R.TEMPLATE), (ethanol, R.SELECTION)), (recovered, wash))
    g.discard(wash, "Physical recovery; class-specific purity unquantified")
    g.sequence(recovered, SequencingPlan(limitation="Published Illumina NextSeq. Actual plate/index and read masks unassigned."))
    return g
