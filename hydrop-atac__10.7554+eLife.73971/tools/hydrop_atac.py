"""Molecular construct model for HyDrop-ATAC (De Rop et al., 2022)."""
from __future__ import annotations

import illumina as il
from tagmentation import compact_gapped_duplex
import nextera as nx
import rt
import seqprimers as sp
from protocol_model import molecule, role
from chemdraw import Construct, Scene, Segment, complement_segments, duplex_rows, feature, revcomp
from assembly_geometry import dna_window
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, Terminal, InputRole,MaterialKind,MolecularRelation,ProtocolGraph,SequencingPlan,StepKind)


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


# Source oligos.  One real member of each barcode/index plate is retained for the
# transcription checks; public molecular diagrams use placeholders for variable bases.
T7_PROMOTER = "TAATACGACTCACTATAGGG"
# The printed oligo has eight consecutive Ts: seven before the promoter's initial T.
ACRYDITE_PRIMER = "T" * 7 + T7_PROMOTER + rt.SMART_HANDLE + "AC"
PLATE1_FIRST = "GCAGTAGCTGTGTAGCAAGTGTACTCTGCG"
PLATE2_FIRST = "AGGGTACTCGTTAGTTGGACGCAGTAGCTG"
PLATE3_FIRST = "CCGAGCCCACGAGACTGACCGTACTAGGGTACTCG"

LINK1 = revcomp(PLATE1_FIRST[:10])  # CAGCTACTGC on the bead
LINK2 = revcomp(PLATE2_FIRST[:10])  # CGAGTACCCT on the bead
BEAD_HYI7_SITE = "GGAAGCAGTGGTATCAACGCAGAGTAC"  # final 27 nt retained in library
HYI7_SPACER = "CTGTCCGC"
I7_OLIGO_INDEX = "CGCTCAGTTC"
I5_OLIGO_INDEX = "TCGTGGAGCG"


def barcode(name: str) -> Segment:
    digit = next(c for c in reversed(name) if c.isdigit())
    symbol = {"1": "B", "2": "C", "3": "D"}[digit]
    return seg(name, symbol * 10, "cbc", placeholder=True,
               feature=feature(f"cell_bc{digit}", "cell_barcode", "combinatorial",
                               group="cell_id", part=f"round {digit}"))


def bead_oligo() -> Construct:
    """Final 117-nt bead oligo after three 96-way extension rounds.

    Linkers and s7 are derived from the reverse complements of the plate templates,
    preventing the extension direction from being represented inconsistently.
    """
    bead = Construct([
        seg("poly(T) before promoter", "T" * 7),
        seg("T7 promoter", T7_PROMOTER),
        seg("SMART handle", rt.SMART_HANDLE, "tso"),
        seg("AC", "AC"),
        barcode("barcode 1'"),
        seg("linker 1", LINK1, "r1"),
        barcode("barcode 2'"),
        seg("linker 2", LINK2, "r2"),
        barcode("barcode 3'"),
        seg("s7 capture", nx.S7, "s7"),
    ], name="HyDrop-ATAC bead oligo")
    if len(bead) != 117:
        raise ValueError(f"HyDrop bead oligo must be 117 nt, got {len(bead)}")
    return bead


I5_FEATURE = feature("sample_i5", "sample_index", "whitelist", whitelist="published HYi5 primer set")
I7_FEATURE = feature("sample_i7", "sample_index", "whitelist", whitelist="published HYi7 primer set")


def hyi7_primer() -> list[Segment]:
    return [seg("P7", il.P7, "p7"), seg("i7", I7_OLIGO_INDEX, "cbc", feature=I7_FEATURE),
            seg("spacer", HYI7_SPACER), seg("bead-backbone anneal", BEAD_HYI7_SITE, "tso")]


def hyi5_primer() -> list[Segment]:
    return [seg("P5", il.P5, "p5"), seg("i5", I5_OLIGO_INDEX, "cbc", feature=I5_FEATURE),
            seg("s5", nx.S5, "s5"), seg("ME prefix", nx.ME[:7], "me")]


def tagmented_scene() -> Scene:
    """One amplifiable s5/s7 Tn5 product before its two 9-nt gaps are filled."""
    gap = nx.TAGMENTATION_GAP
    core = seg("genomic core", "X" * 24, placeholder=True)
    top = [seg("s5", nx.S5, "s5"), seg("left ME", nx.ME, "me"),
           seg("left 9-nt gap", "X" * gap, placeholder=True), core]
    bottom = [seg("s7", nx.S7, "s7"), seg("right ME", nx.ME, "me"),
              seg("right 9-nt gap", "X" * gap, placeholder=True),
              *complement_segments([core])]
    sc = Scene()
    sc.strand("top", top, label="DNA")
    sc.anneal("bottom", bottom, to="top", pair=("genomic core'", "genomic core"),
              label="DNA")
    sc.anneal("left ME bottom", [seg("left ME'", nx.ME_RC, "me")], to="top",
              pair=("left ME'", "left ME"), label="", mod5="p", above=True)
    sc.anneal("right ME bottom", [seg("right ME'", nx.ME_RC, "me")], to="bottom",
              pair=("right ME'", "right ME"), label="", mod5="p")
    return compact_gapped_duplex(sc, top="top", bottom="bottom",
                                left_short="left ME bottom", right_short="right ME bottom",
                                gap_nt=gap)


def gap_filled_template(insert_nt: int = 28) -> Construct:
    """s5-to-s7' strand available to the released bead primer."""
    return Construct([
        seg("s5", nx.S5, "s5"),
        seg("mosaic end", nx.ME, "me"),
        seg("accessible genomic DNA", "X" * insert_nt, placeholder=True),
        seg("opposite mosaic end", nx.ME_RC, "me"),
        seg("s7 reverse complement", nx.S7_RC, "s7"),
    ], name="gap-filled HyDrop-ATAC fragment")


def capture_scene(insert_nt: int = 28) -> Scene:
    """Released bead oligo annealed to s7' after droplet gap fill."""
    template = gap_filled_template(insert_nt)
    sc = Scene()
    sc.strand("template", list(template), label="template")
    sc.anneal("bead primer", list(bead_oligo()), to="template",
              pair=("s7 capture", "s7 reverse complement"), label="bead primer")
    sc.arrow("bead primer", "linear extension copies the fragment")
    return sc


def bead_primed_product(insert_nt: int = 28) -> Construct:
    """One linear-extension product, 5' bead backbone to copied s5'."""
    return Construct([
        *bead_oligo(),
        seg("copied mosaic end", nx.ME, "me"),
        seg("copied accessible DNA", "X" * insert_nt, placeholder=True),
        seg("copied opposite ME", nx.ME_RC, "me"),
        seg("copied s5", nx.S5_RC, "s5"),
    ], name="cell-barcoded linear product")


SEQ_PRIMERS = tuple(sp.NEXTERA[k] for k in ("R1", "I1", "I2", "R2"))


def final_library(insert_nt: int = 28) -> Construct:
    """Final P5-to-P7' library after HYi5/HYi7 bulk PCR."""
    bead = bead_oligo()
    lib = Construct([
        seg("P5", il.P5, "p5"),
        seg("i5 sample index", I5_OLIGO_INDEX, "cbc",
            feature=I5_FEATURE),
        seg("s5", nx.S5, "s5"),
        seg("mosaic end", nx.ME, "me"),
        seg("accessible genomic DNA", "X" * insert_nt, placeholder=True),
        seg("opposite mosaic end", nx.ME_RC, "me"),
        seg("s7 reverse complement", nx.S7_RC, "s7"),
        barcode("barcode 3"),
        seg("linker 2, plate orientation", revcomp(bead.get("linker 2").top), "r2"),
        barcode("barcode 2"),
        seg("linker 1, plate orientation", revcomp(bead.get("linker 1").top), "r1"),
        barcode("barcode 1"),
        seg("bead-backbone tail", revcomp(BEAD_HYI7_SITE), "tso"),
        seg("HYi7 spacer reverse complement", revcomp(HYI7_SPACER)),
        seg("i7 reverse complement", revcomp(I7_OLIGO_INDEX), "cbc",
            feature=I7_FEATURE),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="HyDrop-ATAC sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS)
    if problems:
        raise ValueError("invalid final HyDrop-ATAC construct: " + "; ".join(problems))
    return lib


def primer_landings(lib: Construct | None = None) -> list[tuple[sp.SeqPrimer, sp.Landing]]:
    lib = lib or final_library()
    out = []
    for primer in SEQ_PRIMERS:
        hit = sp.locate(lib, primer)
        if hit is None:
            raise ValueError(f"{primer.name} does not land on {lib.name}")
        out.append((primer, hit))
    return out


def index1_layout() -> list[tuple[str, str]]:
    """Published 52-cycle cell-barcode read, derived from final-library segments."""
    lib = final_library()
    names = [
        ("barcode 3", "cell barcode 3"),
        ("linker 2, plate orientation", "linker 2"),
        ("barcode 2", "cell barcode 2"),
        ("linker 1, plate orientation", "linker 1"),
        ("barcode 1", "cell barcode 1"),
    ]
    rows, cycle = [], 1
    for name, label in names:
        end = cycle + len(lib.get(name)) - 1
        rows.append((f"{cycle}&ndash;{end}", label))
        cycle = end + 1
    rows.append((f"{cycle}&ndash;52", "bead-backbone tail"))
    return rows


def protocol_graph() -> ProtocolGraph:
    source="Defining source: https://doi.org/10.7554/eLife.73971"
    graph=ProtocolGraph("HyDrop-ATAC",authority=source)
    precursor=graph.input("bead_precursor","acrydite hydrogel bead primer",
                          MaterialKind.ADAPTER)
    barcode_plates=graph.input("barcode_plates","three 96-way barcode extension plates",
                               MaterialKind.OLIGO)
    bead_pol=graph.input("bead_polymerase","bead-extension polymerase",MaterialKind.CATALYST)
    bead=graph.product("barcoded_bead",bead_oligo().name,MaterialKind.ADAPTER,state=bead_oligo())
    graph.react("bead_synthesis","Build the three-round split-pool-barcoded bead oligo",
                StepKind.EXTENSION,
                ((precursor,InputRole.TEMPLATE),(barcode_plates,InputRole.STRUCTURAL),
                 (bead_pol,InputRole.CATALYST)),(bead,))
    nuclei=graph.input("nuclei","permeabilized nuclei",MaterialKind.BIOLOGICAL,primary=True)
    transposome=graph.input("transposome","s5/s7 Tn5 transposome",MaterialKind.ADAPTER)
    adapter = graph.product("transposome_adapter", "s5/s7 adapter contribution of the loaded transposome",
                            MaterialKind.ADAPTER)
    enzyme = graph.product("transposome_enzyme", "Tn5 activity of the same loaded transposome",
                           MaterialKind.CATALYST)
    graph.react("transposome_roles", "Identify the adapter and catalyst roles of the loaded transposome",
                StepKind.GENERIC, ((transposome, InputRole.TEMPLATE),), (adapter, enzyme),
                changes_molecule=False)
    tagged=graph.product("tagmented_chromatin","s5/s7-tagmented accessible chromatin",
                         MaterialKind.MOLECULAR,state=tagmented_scene())
    off_products = graph.product("tagment_waste", "Other tagmentation products in the same reaction",
                                 MaterialKind.MOLECULAR)
    graph.react("tagment","Tagment nuclei in bulk with s5 and s7 adaptors",
                StepKind.TAGMENTATION,
                ((nuclei,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                 (enzyme,InputRole.CATALYST)),(tagged,off_products))
    bsa = graph.input("post_tagmentation_bsa", "BSA in PBS for nuclear recovery", MaterialKind.CONDITION)
    recovered = graph.product("recovered_tagged_nuclei", "Tagmented nuclei resuspended in BSA/PBS",
                              MaterialKind.MOLECULAR, state=tagged.state)
    supernatant = graph.product("post_tagmentation_supernatant", "Removed pelleting supernatant",
                                MaterialKind.WASTE)
    graph.react("recover_tagged_nuclei", "Pellet the tagmented nuclei and resuspend them in BSA/PBS",
                StepKind.CLEANUP, ((tagged, InputRole.TEMPLATE), (off_products, InputRole.TEMPLATE),
                                   (bsa, InputRole.CONDITION)), (recovered, supernatant))
    graph.discard(supernatant, "Removed during nuclear recovery; individual product fates are unassigned.")
    graph.declare_reviewed_scope(("post_tagmentation_bsa", "recover_tagged_nuclei"),
                                 "Defining Methods, HyDrop-ATAC library preparation")
    mix_source = "Published HyDrop-ATAC Methods, PMC8993220 line 408"
    pcr_mix = graph.input("droplet_pcr_mix", "Prepared HyDrop-ATAC emulsion PCR mix",
                          MaterialKind.MOLECULAR, source=mix_source)
    dtt = graph.product("dtt", "DTT contribution in the prepared emulsion PCR mix",
                        MaterialKind.CONDITION)
    gap_pol = graph.product("gap_fill_polymerase", "Phusion HF and Deep Vent polymerase "
                            "contributions in the prepared mix", MaterialKind.CATALYST)
    dntps = graph.product("gap_fill_dntps", "Deoxynucleotides in the prepared mix",
                          MaterialKind.MOLECULAR)
    graph.react("emulsion_pcr_components", "Identify co-present contributions of one PCR mix",
                StepKind.GENERIC, ((pcr_mix,InputRole.TEMPLATE),), (dtt,gap_pol,dntps),
                changes_molecule=False, source=mix_source)
    pre_emulsion = graph.product("tagged_nuclei_in_pcr_mix",
                                 "Recovered tagmented nuclei in the prepared PCR mix",
                                 MaterialKind.MOLECULAR, state=recovered.state)
    graph.react("prepare_emulsion_pcr", "Combine recovered tagmented nuclei and PCR mix",
                StepKind.GENERIC, ((recovered,InputRole.TEMPLATE),(pcr_mix,InputRole.STRUCTURAL)),
                (pre_emulsion,), changes_molecule=False, source=mix_source)
    graph.declare_reviewed_scope(("droplet_pcr_mix","emulsion_pcr_components","prepare_emulsion_pcr"),
                                 mix_source)
    droplets=graph.input("droplet_device","HyDrop droplet generator",MaterialKind.CONDITION)
    productive=graph.product("productive_droplets","droplets containing tagmented nucleus and bead",
                              MaterialKind.MOLECULAR,state=tagmented_scene())
    empty=graph.product("unproductive_droplets","droplets without a usable nucleus/bead pair",
                        MaterialKind.WASTE)
    graph.react("partition","Co-encapsulate tagmented nuclei with barcoded beads",
                StepKind.PARTITION,
                ((pre_emulsion,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),
                 (droplets,InputRole.CONDITION)),(productive,empty))
    graph.discard(empty,"unproductive droplets do not contribute indexed library molecules")
    released_state = tagmented_scene()
    released_state.strand("released bead primers", bead_oligo().segments,
                          label="Released primer family co-present with tagmented DNA")
    released=graph.product("released_primer","released bead primers with tagmented template",
                           MaterialKind.MOLECULAR,state=released_state)
    matrix=graph.product("bead_matrix","insoluble hydrogel bead remnants",MaterialKind.WASTE)
    graph.react("release_bead","Dissolve the hydrogel bead and release its primers",
                StepKind.SOLUBILIZATION,
                ((productive,InputRole.TEMPLATE),(dtt,InputRole.CONDITION)),(released,matrix))
    graph.discard(matrix,"the hydrogel matrix is not part of the library")
    filled=graph.product("gap_filled",gap_filled_template().name,MaterialKind.MOLECULAR,
                         state=gap_filled_template())
    graph.react("gap_fill","Fill the two 9-nt Tn5 gaps",StepKind.EXTENSION,
                ((released,InputRole.TEMPLATE),(dntps,InputRole.STRUCTURAL),
                 (gap_pol,InputRole.CATALYST)),(filled,))
    linear_reference = bead_primed_product()
    product=graph.product("linear_product",linear_reference.name,MaterialKind.MOLECULAR,
                          state=linear_reference)
    graph.react("linear_extension","Prime s7-prime and linearly copy fragments for 13 cycles",
                StepKind.EXTENSION,
                ((filled,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),
                 (gap_pol,InputRole.CATALYST)),(product,))
    recovery_source = "Published HyDrop-ATAC Methods, recovery of thermocycled emulsion"
    recovery_agent = graph.input("emulsion_recovery_mix", "Recovery agent, GITC buffer and DTT",
                                 MaterialKind.CONDITION, source=recovery_source)
    aqueous = graph.product("linear_aqueous", "Aqueous fraction containing the linear copies",
                            MaterialKind.MOLECULAR, state=product.state)
    other_phase = graph.product("removed_emulsion_phase", "Nonretained emulsion phase",
                                MaterialKind.WASTE)
    graph.react("break_emulsion", "Recover the aqueous phase after thermocycling",
                StepKind.EXTRACTION, ((product, InputRole.TEMPLATE),
                                      (recovery_agent, InputRole.CONDITION)),
                (aqueous, other_phase), source=recovery_source)
    graph.discard(other_phase, "Only the aqueous phase proceeds to magnetic recovery")
    graph.declare_reviewed_scope(("break_emulsion", "emulsion_recovery_mix"), recovery_source)
    recovered = aqueous
    for step_id, medium in (("linear_dynabead_cleanup", "Dynabeads"),
                            ("linear_ampure_cleanup", "AMPure beads")):
        beads = graph.input(step_id + "_beads", medium, MaterialKind.SELECTION, source=recovery_source)
        eluate = graph.product(step_id + "_eluate", f"Linear-copy eluate recovered with {medium}",
                               MaterialKind.MOLECULAR, state=product.state)
        excluded = graph.product(step_id + "_excluded", f"Nonretained fractions from {medium}",
                                 MaterialKind.WASTE)
        graph.react(step_id, f"Recover linear copies with {medium}", StepKind.CLEANUP,
                    ((recovered, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (eluate, excluded), source=recovery_source)
        graph.discard(excluded, "Excluded during magnetic-bead recovery")
        graph.declare_reviewed_scope((step_id, beads.id), recovery_source)
        recovered = eluate
    hyi5_reference = Construct(hyi5_primer(), name="HYi5 bulk-PCR primer")
    hyi5=graph.input("hyi5","HYi5 bulk-PCR primer",MaterialKind.OLIGO,
                     state=hyi5_reference)
    hyi7=graph.input("hyi7","HYi7 bulk-PCR primer",MaterialKind.OLIGO,
                     state=Construct(hyi7_primer()))
    pcr_pol=graph.input("pcr_polymerase","bulk-PCR polymerase",MaterialKind.CATALYST)
    opening = PrimerExtension(
        linear_reference, hyi5_reference, len(nx.S5) + 7,
        "The printed HYi5 pairs through s5 and seven mosaic-end bases on the released "
        "linear copy. The P5 and i5 regions remain a 5′ primer overhang.")
    copy_reference = opening.product("first HYi5 extension")
    first_state = Scene()
    first_state.strand("HYi5 copy", list(copy_reference), label=copy_reference.name)
    copied = graph.product("hyi5_extended", copy_reference.name, MaterialKind.MOLECULAR,
                           state=first_state, chemical_state=copy_reference, inferred=True)
    graph.react("index_first_copy","Extend HYi5 on the linear single strand within bulk PCR",
                StepKind.EXTENSION,
                ((recovered,InputRole.TEMPLATE),(hyi5,InputRole.STRUCTURAL),
                 (pcr_pol,InputRole.CATALYST)),(copied,),geometry=opening)
    second=PrimerExtension(copy_reference, hyi7.state, len(BEAD_HYI7_SITE),
                           "HYi7 contacts the copied bead-backbone sequence on the first daughter.")
    complete=second.product("Representative completed HyDrop-ATAC strand")
    pair=Scene()
    pair.strand("HYi7 copy",list(complete))
    _, contact_end = second.site()
    paired_region = dna_window(copy_reference, 0, contact_end, prefix="", whole_placeholders=True)
    overhang = dna_window(copy_reference, contact_end, len(copy_reference), prefix="Unpaired / ",
                          whole_placeholders=True)
    pair.anneal("HYi5 copy",[*paired_region, *overhang],to="HYi7 copy",
                pair=(paired_region[0].name,complete.segments[-1].name),
                unpaired=tuple(part.name for part in [*overhang, *(part for part in paired_region
                                                                 if part.placeholder)]))
    founded=graph.product("hyi7_extended",complete.name,MaterialKind.MOLECULAR,
                          state=pair,chemical_state=complete,inferred=True)
    graph.react("index_second_copy","INFERRED within bulk PCR — extend HYi7 from the new bead site",
                StepKind.EXTENSION,
                ((copied,InputRole.TEMPLATE),(hyi7,InputRole.STRUCTURAL),
                 (pcr_pol,InputRole.CATALYST)),(founded,),geometry=second)
    graph.declare_reviewed_scope(("index_second_copy",founded.id),source)
    final=final_library()
    amplified=graph.product("amplified_library", "Indexed library before size selection",
                            MaterialKind.MOLECULAR, state=complete)
    graph.react("library_pcr","Add flow-cell adapters and sample indexes with HYi5/HYi7",
                StepKind.PCR,
                ((founded,InputRole.TEMPLATE),(hyi5,InputRole.STRUCTURAL),
                 (hyi7,InputRole.STRUCTURAL),(pcr_pol,InputRole.CATALYST)),(amplified,),
                geometry=PCRGeometry.exact(
                    complete,
                    PCRPrimer("HYi7",hyi7.state.top(),anneal_nt=len(BEAD_HYI7_SITE)),
                    PCRPrimer("HYi5",hyi5.state.top(),anneal_nt=len(nx.S5)+7),
                    statement="Both primer sites are present after the two modelled copies."),
                relations=(MolecularRelation.PCR_PRODUCT,))
    sizing_source = "Published HyDrop-ATAC Methods and cited protocol bxsbpnan, double-sided purification"
    first_beads = graph.input("size_first_beads", "0.4× AMPure beads", MaterialKind.SELECTION)
    supernatant = graph.product("size_supernatant", "Retained supernatant after first bead cut",
                                MaterialKind.MOLECULAR, state=amplified.state)
    first_pellet = graph.product("size_first_pellet", "Excluded first bead pellet", MaterialKind.WASTE)
    graph.react("size_first", "Retain the supernatant after the 0.4× bead cut", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (first_beads, InputRole.SELECTION)),
                (supernatant, first_pellet), changes_molecule=False)
    graph.discard(first_pellet, "Separated at the first bead cut")
    second_beads = graph.input("size_second_beads", "AMPure beads to 1.2× total",
                              MaterialKind.SELECTION)
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=supernatant.state)
    excluded = graph.product("size_second_excluded", "Second supernatant and wash fractions",
                             MaterialKind.WASTE)
    graph.react("size_second", "Recover the final library at 1.2× and elute in EB-DTT",
                StepKind.CLEANUP, ((supernatant, InputRole.TEMPLATE), (second_beads, InputRole.SELECTION)),
                (library, excluded), changes_molecule=False)
    graph.discard(excluded, "Excluded during final bead recovery")
    graph.declare_reviewed_scope(("size_first_beads", "size_first", "size_second_beads",
                                  "size_second"), sizing_source)
    qc_source = "Paper-linked HyDrop-ATAC v1.0, protocols.io bxsbpnan, step 7.6."
    sizing = graph.product("bioanalyzer_aliquot", "Final library aliquot for Bioanalyzer sizing",
                           MaterialKind.QC)
    quant = graph.product("qubit_aliquot", "Final library aliquot for Qubit quantification",
                          MaterialKind.QC)
    retained = graph.product("library_stock_after_qc", "Retained library stock after analytical allocation",
                             MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_final_qc", "Allocate separate Qubit and Bioanalyzer aliquots",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (sizing, quant, retained),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(sizing.id, Disposition.QC, "Outside the library stock."))
    graph.mark_terminal(Terminal(quant.id, Disposition.QC, "Outside the library stock."))
    pooling_source = "Paper-linked HyDrop-ATAC v1.0, protocols.io bxsbpnan, bulk PCR and sample index guidance."
    contribution = graph.product("selected_pool_aliquot", "Selected contribution from the retained library",
                                 MaterialKind.LIBRARY, state=retained.state)
    reserve = graph.product("pooling_remainder", "Remaining retained library outside this pool, if any",
                            MaterialKind.LIBRARY, state=retained.state)
    graph.react("allocate_pool_aliquot", "Allocate a library contribution for the pooled option",
                StepKind.SPLIT, ((retained, InputRole.TEMPLATE),), (contribution, reserve),
                changes_molecule=False, source=pooling_source)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED, "Amount and fate of the remainder are unassigned."))
    peer_state = molecule("Independent HyDrop-ATAC libraries",
                          (role("Separate molecules with different i5 sample indexes"),))
    other_libraries = graph.input("other_hydrop_libraries", "Separate HyDrop-ATAC libraries with distinct i5 indexes",
                                  MaterialKind.LIBRARY, source=pooling_source, state=peer_state)
    selected_rows = duplex_rows(contribution.state, label="Selected HyDrop-ATAC duplex",
                               unpaired=tuple(p.name + "'" for p in contribution.state if p.is_role_token()))
    pool = graph.product("sequencing_pool", "Illustrated pooled HyDrop-ATAC sequencing preparation",
                         MaterialKind.LIBRARY, state=(*selected_rows, *peer_state.rows()))
    graph.react("pool_libraries", "Pool samples by distinct i5 indexes", StepKind.POOL,
                ((contribution, InputRole.TEMPLATE), (other_libraries, InputRole.TEMPLATE)),
                (pool,), changes_molecule=False, source=pooling_source)
    graph.declare_reviewed_scope(("allocate_final_qc",), qc_source)
    graph.declare_reviewed_scope(("allocate_pool_aliquot", "other_hydrop_libraries", "pool_libraries", pool.id),
                                 pooling_source)
    lengths={"Read 1":50,"Index 1 (i7)":52,"Index 2 (i5)":10,"Read 2":50}
    run_source = 'Published HyDrop-ATAC sequencing, PMC8993220 JATS line 424'
    platform = graph.input("sequencing_platform", 'Illumina NextSeq 500 or NextSeq 2000',
                           MaterialKind.CONDITION, source=run_source)
    submitted = graph.product("submitted_library", "Physically retained library submitted for acquisition",
                              MaterialKind.LIBRARY, state=pool.state)
    graph.react("submit_library", 'Submit the retained HyDrop-ATAC pool for sequencing',
                StepKind.GENERIC, ((pool, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((platform.id, "submit_library", submitted.id), run_source)
    graph.sequence(submitted,SequencingPlan(
        library=contribution.state,primers=SEQ_PRIMERS,acquired_roles=tuple(lengths),read_lengths=lengths,
        read_uses={"Read 1":"include","Index 1 (i7)":"extract",
                   "Index 2 (i5)":"demultiplex","Read 2":"include"},
        limitation="The published HyDrop-ATAC run uses a NextSeq 500 or 2000. Index 1 "
                   "reads the cell-barcode interval; processing removes its intervening adapter "
                   "sequences. Index 2 reads the sample index that distinguishes the separate pool "
                   "contributions. The primer map uses the selected contribution and standard Nextera references."))
    graph.declare_reviewed_scope((
        "bead_precursor","barcode_plates","bead_polymerase","bead_synthesis","nuclei",
        "transposome","transposome_roles","tagment","droplet_device","partition","dtt","release_bead",
        "gap_fill_polymerase","gap_fill_dntps","gap_fill","linear_extension","hyi5",
        "hyi7","pcr_polymerase","index_first_copy","library_pcr","library"),source)
    return graph.require_publishable()
