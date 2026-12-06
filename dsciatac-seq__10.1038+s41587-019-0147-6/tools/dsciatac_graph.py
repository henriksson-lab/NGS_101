"""Source-owned graph for the two-level dsciATAC-seq branch."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "dscatac-seq__10.1038+s41587-019-0147-6" / "tools"))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import dscatac as D
import nextera as nx
from chemdraw import Construct, Scene, Segment, revcomp
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, StepKind

ASSEMBLY = D.SOURCE + " (Methods 'Assembly of indexed Tn5 transposome complexes'; Supplementary Table 6)"
WELLS = D.SOURCE + " (Methods 'Species mixing controls': 24/48/96-plex wells, pooled and washed without Tn5)"


ME_COMPLEMENT_WRITTEN = "/5Phos/CTGTCTCTTATACA/3ddC/"
ME_COMPLEMENT = "CTGTCTCTTATACA" + "C"


def me_complement_parts():
    return [Segment("complementary 14-base DNA tract", ME_COMPLEMENT[:-1], "me"),
            Segment("terminal ddC", ME_COMPLEMENT[-1:], "me",
                    note="Physical 3′ dideoxy-C; no 3′ hydroxyl")]


def annealed_adaptor_scene():
    paired_bases = revcomp(ME_COMPLEMENT)
    if not nx.ME.endswith(paired_bases):
        raise ValueError("The complete modified 15-mer must pair at the ME terminus")
    indexed = D.tn5_r1("dsciATAC-seq")[:-1]
    sc = Scene()
    for name, prefix in (("indexed Read 1", indexed), ("Read 2", [Segment("s7",nx.S7,"s7")])):
        sc.strand(name, [*prefix,
                         Segment("exposed ME bases",nx.ME[:-len(paired_bases)],"me"),
                         Segment("paired distal ME",paired_bases,"me")],
                  label=name + " transferable adaptor")
        sc.anneal(name+" complement",me_complement_parts(),to=name,
                  pair=("terminal ddC", "paired distal ME"),
                  label="non-transfer strand",mod5="p",mod3="ddC")
    return sc


def protocol_graph() -> ProtocolGraph:
    graph = ProtocolGraph("dsciATAC-seq", authority=D.SOURCE)
    nuclei = graph.input("nuclei", "intact cells or nuclei, one aliquot per well", MaterialKind.BIOLOGICAL,
                         primary=True)
    r1 = graph.input("indexed_r1_adaptor",
                     "Nextera Read 1 adaptor with 6-nt barcode (one of 96, HPLC-purified)",
                     MaterialKind.ADAPTER, state=tuple(D.tn5_r1("dsciATAC-seq")), source=ASSEMBLY)
    r2 = graph.input("r2_adaptor", "Nextera Read 2 adaptor", MaterialKind.ADAPTER,
                     state=(Segment("s7", nx.S7, "s7"), Segment("ME", nx.ME, "me")), source=ASSEMBLY)
    me_comp = graph.input("me_complement",
                          "ME-complementary oligo " + ME_COMPLEMENT_WRITTEN,
                          MaterialKind.OLIGO, state=Construct(me_complement_parts()),
                          source=ASSEMBLY)
    anneal = graph.input("anneal_condition",
                         "1:1:2 R1:R2:ME-complement, 100 uM in 50 mM NaCl; 85 C, -1 C/min to 20 C, 2 min",
                         MaterialKind.CONDITION, source=ASSEMBLY)
    annealed = graph.product("annealed_adaptors", "annealed indexed s5 and s7 ME duplexes",
                             MaterialKind.ADAPTER, state=annealed_adaptor_scene(), source=ASSEMBLY)
    graph.react("anneal_adaptors", "Anneal each indexed R1 adaptor and the R2 adaptor to the ME complement",
                StepKind.HYBRIDIZATION,
                ((r1, InputRole.TEMPLATE), (r2, InputRole.TEMPLATE), (me_comp, InputRole.STRUCTURAL),
                 (anneal, InputRole.CONDITION)), (annealed,), source=ASSEMBLY)
    tn5 = graph.input("tn5", "purified Tn5 (14.8 µM)", MaterialKind.CATALYST, source=ASSEMBLY)
    load_condition = graph.input("load_condition", "Dilute in glycerol, mix 1:1 with Tn5, 30 min at room temperature",
                                 MaterialKind.CONDITION, source=ASSEMBLY)
    loaded = graph.product("loaded_transposome","well-specific indexed Tn5 preparation",
                           MaterialKind.ADAPTER,state=annealed.state,source=ASSEMBLY)
    graph.react("load_transposome","Load Tn5 with the annealed indexed adaptors",
                StepKind.GENERIC,((annealed,InputRole.TEMPLATE),(tn5,InputRole.CATALYST),
                                  (load_condition,InputRole.CONDITION)),(loaded,),
                changes_molecule=False,source=ASSEMBLY)
    tagged = graph.product("tagmented_cells", "well-specific Tn5-barcoded tagmented cells",
                           MaterialKind.MOLECULAR, source=WELLS)
    graph.react("tagment", "Tagment that well’s cells with its loaded indexed transposome",
                StepKind.TAGMENTATION,
                ((nuclei, InputRole.TEMPLATE), (loaded, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagged,), source=WELLS)
    peer_nuclei = graph.input("other_indexed_well_cells", "Separate cell aliquots in the other wells",
                              MaterialKind.BIOLOGICAL, source=WELLS, primary=True)
    peer_transposomes = graph.input("other_well_transposomes", "Index-specific Tn5 preparations for other wells",
                                    MaterialKind.ADAPTER, source=WELLS)
    other_wells = graph.product("other_tagmented_wells", "Independently tagmented cells in the other wells",
                                MaterialKind.MOLECULAR, source=WELLS)
    graph.react("tagment_other_wells", "Tagment the other wells independently with their own indexes",
                StepKind.TAGMENTATION,
                ((peer_nuclei, InputRole.TEMPLATE), (peer_transposomes, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (other_wells,), source=WELLS)
    graph.declare_reviewed_scope((peer_nuclei.id, peer_transposomes.id, "tagment_other_wells"), WELLS)
    pool = graph.product("unwashed_cell_pool", "Combined Tn5-barcoded cells before washing",
                         MaterialKind.MOLECULAR, source=WELLS)
    graph.react("pool_indexed_wells", "Pool cells from the separately tagmented wells",
                StepKind.POOL, ((tagged, InputRole.TEMPLATE), (other_wells, InputRole.TEMPLATE)),
                (pool,), source=WELLS, changes_molecule=False)
    wash = graph.input("wash_buffer", "tagmentation buffer without Tn5", MaterialKind.SELECTION, source=WELLS)
    pooled_view = Scene()
    pooled_view.strand("retained indexed chromatin", [
        Segment("Gap-bearing products from multiple indexed wells",
                "[Tagmented nuclei with well-specific indexes]", placeholder=True),
    ], label="Pooled indexed chromatin entering droplets")
    pooled = graph.product("pooled_cells", "pooled, washed Tn5-barcoded cells", MaterialKind.MOLECULAR,
                           state=pooled_view, source=WELLS)
    wash_waste = graph.product("wash_waste", "wash supernatant", MaterialKind.WASTE, source=WELLS)
    graph.react("pool_wash", "Wash pooled cells with tagmentation buffer without Tn5",
                StepKind.CLEANUP, ((pool, InputRole.TEMPLATE), (wash, InputRole.SELECTION)),
                (pooled, wash_waste), source=WELLS)
    graph.discard(wash_waste, "wash supernatant is removed")
    D.droplet_library(graph, pooled, protocol="dsciATAC-seq")
    graph.declare_reviewed_scope((
        "nuclei", "indexed_r1_adaptor", "r2_adaptor", "me_complement", "anneal_condition",
        "anneal_adaptors", "tn5", "load_condition", "load_transposome", "tagment", "other_tagmented_wells",
        "pool_indexed_wells", "wash_buffer", "pool_wash", *D.DROPLET_SCOPE), D.SOURCE)
    return graph.require_publishable()
