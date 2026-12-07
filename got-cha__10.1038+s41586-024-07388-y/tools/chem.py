from types import SimpleNamespace
from chemdraw import Scene, Construct, Segment, feature, revcomp
import illumina
import nextera as nx
import seqprimers as sp
from multimodal_protocols import Definition
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import chain, molecule, role
from rna_cell_assays import single

# Published Methods scATAC-seq with GoT-ChA: the 16-cycle i5 reports
# the 10x cell barcode, whereas the eight-base RPI-X window identifies a sample.
CELL = role("10x scATAC cell barcode", length_bp=16,
            molecular_feature=feature("cell_barcode", "cell_barcode", "unknown"))
SAMPLE = role("RPI-X sample index", length_bp=8,
              molecular_feature=feature("sample_index", "sample_index", "unknown"))
ATAC_INDEX = feature("parent_atac_sample_index", "sample_index", "unknown")
READ_LENGTHS = {"Read 1": 50, "Index 1 (i7)": 8, "Index 2 (i5)": 16, "Read 2": 50}
ACQUIRED_ROLES = tuple(READ_LENGTHS)

# Published version (Izzo, Myers et al., Nature 2024; PMC11139586) supersedes the
# bioRxiv preprint 10.1101/2022.05.11.491515 for every value below.
DEFINITION = Definition("GoT-ChA — genotyping of targeted loci with chromatin accessibility", "10.1038/s41586-024-07388-y",
        "Izzo, Myers et al., <i>Nature</i> (2024)", "Two locus-specific GoT-ChA primers (GoT-ChA_R1N with a Read 1N handle, and GoT-ChA_Rev) join the 10x scATAC in-droplet barcoding PCR, exponentially amplifying the target while ATAC fragments are linearly barcoded; a biotinylated hemi-nested PCR, streptavidin pull-down and on-bead indexing then enrich the variant without losing the ATAC cell barcode.",
        "NovaSeq 6000 paired-end: Read 1N 50 cycles, i7 index 8 cycles (sample index), i5 index 16 cycles (10x cell barcode), Read 2N 50 cycles. Primers place the variant within 50 bp of the Read 1N or Read 2 handle, linking genotype to the parent accessibility profile by cell barcode.", "01_got_cha.html")
P5 = illumina.P5  # Methods line 215 prints the 29-nt P5 primer.
RPI_X_3PRIME = "GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"  # Methods line 215 / Supp. Table 1 row 33.
NESTED_HANDLE = "CCTTGGCACCCGAGAATTCCA"
RPI_X_INDEX = "N" * 8
RPI_X = illumina.P7 + RPI_X_INDEX + RPI_X_3PRIME
P5_END = Segment("P5 end", P5, "p5", inferred=True)
TARGET_BODY = (
    CELL,
    role("unassigned Read 1N and genomic target region"),
)
NESTED_AMPLICON = Construct([
    P5_END, *TARGET_BODY,
    Segment("site for the 3′ end of RPI-X", revcomp(NESTED_HANDLE), "r2", inferred=True),
], name="Genotype hemi-nested product, conserved ends")
INDEX_PCR = PCRGeometry.exact(
    NESTED_AMPLICON, PCRPrimer("P5", P5, len(P5)),
    PCRPrimer("RPI-X", RPI_X, len(NESTED_HANDLE)),
    statement="The published RPI-X primer anneals through its 3′ match to the "
              "nested primer's conserved handle. P5 reuses the other endpoint. "
              "The variable genomic target, full bead junction and chosen index are outside scope.")
CAVEAT = ("INFERRED — conserved P5 and nested-handle placement derives from the two published amplification steps. The genotype target and bead junction remain open. Values follow the published article (Methods “scATAC-seq with GoT-ChA”, Supplementary Table 1); the 2022 preprint is superseded. "
          "Published discrepancies: (1) Methods (single-target) describe GoT-ChA_Rev as a plain 20–22-bp locus-specific primer and add the IS2 handle only in the multiplex section, whereas Supplementary Table 1 lists every GoT-ChA_Rev with the IS2 handle AGCAAGTGAGAAGCATCGTGTC; the drawn single-target route leaves that 5′ handle unassigned. "
          "(2) Methods print P5 as AATGATACGGCGACCACCGAGATCTACAC (29 nt); Supplementary Table 1 “Common Primers” lists p5 as AATGATACGGCGACCACCGAGA (22 nt). The model uses the Methods sequence. "
          "The polymerase for the hemi-nested and indexing PCRs is not named in that passage. The multiplex-adapted route (P5/IS2 pre-amplification, 8 cycles; hemi-nested PCR 8 cycles) and ASAP-seq integration are not drawn.")


def population_state(label, *populations):
    """Each supplied tuple is one molecule/population, not a shared covalent chain."""
    sc=Scene()
    for index,parts in enumerate(populations):
        sc.strand(f"population {index+1}",parts,label=f"{label}: population {index+1}")
    return sc


def _gotcha_graph(d, final):
    source = f"{d.citation}; doi:{d.doi}"
    graph = ProtocolGraph(d.title, authority=source)
    cells = graph.input("cells", "single-cell ATAC reaction containing a target genomic locus",
                        MaterialKind.BIOLOGICAL, state=_gotcha().initial, primary=True)
    bead_primer = graph.input("bead_primer", "10x gel-bead cell-barcode primer",
                              MaterialKind.OLIGO)
    locus_primer = graph.input("locus_primer",
                               "GoT-ChA_R1N primer (Read 1N handle + 20–22-bp locus sequence)",
                               MaterialKind.OLIGO)
    rev_primer = graph.input("locus_rev_primer",
                             "GoT-ChA_Rev primer (20–22-bp locus sequence; IS2 handle in Supp. Table 1)",
                             MaterialKind.OLIGO)
    polymerase = graph.input("extension_polymerase", "10x barcoding reaction polymerase",
                             MaterialKind.CATALYST)
    barcoded = graph.product("barcoded_products", "cell-barcoded ATAC and target-locus products",
                             MaterialKind.MOLECULAR,
                             state=population_state('barcoded ATAC and target molecules',(CELL,role("accessible-chromatin fragments"),),(CELL,role("target-locus amplicon"),)))
    graph.react("barcode_extension", "In-droplet barcoding PCR with 1 µL 22.5 µM GoT-ChA primer mix (exponential target, linear ATAC)",
                StepKind.EXTENSION,
                ((cells, InputRole.TEMPLATE), (bead_primer, InputRole.STRUCTURAL),
                 (locus_primer, InputRole.STRUCTURAL), (rev_primer, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)),
                (barcoded,))
    recovery_source = source + " Methods, scATAC-seq with GoT-ChA, modified post-GEM step 3.2"
    post_gem_beads = graph.input("post_gem_spri", "SPRIselect for post-GEM cleanup",
                                 MaterialKind.SELECTION)
    elution = graph.input("post_gem_eluent", "45.5 µL Elution Solution I for bead elution",
                          MaterialKind.CONDITION)
    post_gem = graph.product("post_gem_eluate", "Recovered post-GEM mixed DNA eluate",
                             MaterialKind.MOLECULAR, state=barcoded.state)
    post_gem_waste = graph.product("post_gem_waste", "Removed SPRIselect fractions",
                                   MaterialKind.WASTE)
    graph.react("recover_post_gem", "Recover barcoded DNA from the post-GEM SPRIselect beads",
                StepKind.CLEANUP,
                ((barcoded, InputRole.TEMPLATE), (post_gem_beads, InputRole.SELECTION),
                 (elution, InputRole.CONDITION)), (post_gem, post_gem_waste),
                changes_molecule=False, source=recovery_source)
    graph.discard(post_gem_waste, "Outside the recovered post-GEM eluate.")
    atac = graph.product("atac_branch", "parent scATAC branch", MaterialKind.MOLECULAR,
                         state=post_gem.state)
    target = graph.product("target_branch", "target-enrichment aliquot", MaterialKind.MOLECULAR,
                           state=post_gem.state)
    graph.react("split_branches", "Allocate 5 µL of eluate to GoT-ChA and 40 µL to ATAC",
                StepKind.SPLIT, ((post_gem, InputRole.TEMPLATE),), (atac, target),
                changes_molecule=False)
    reviewed = ["cells", "bead_primer", "locus_primer", "locus_rev_primer", "extension_polymerase",
                "barcode_extension", "post_gem_spri", "post_gem_eluent", "recover_post_gem",
                "split_branches"]
    atac_final = Construct([role("P5 / 10x scATAC end"), CELL,
                            role("accessible-chromatin insert"),
                            role("Plate N Set A sample index", length_bp=8, molecular_feature=ATAC_INDEX),
                            role("P7 / 10x scATAC end")], name="GoT-ChA parent ATAC endpoint roles")
    atac_library = graph.product("atac_library", "GoT-ChA parent ATAC sequencing library",
                                 MaterialKind.LIBRARY, state=atac_final)
    atac_index_source = "10x CG000209 Rev F, Step 4.1 and Appendix p. 50"
    index_pattern = Construct([
        Segment("P7", illumina.P7),
        Segment("unassigned sample index member", "N" * 8, placeholder=True,
                feature=ATAC_INDEX),
        Segment("partial Read 2N", nx.S7),
    ], name="Single Index Plate N Set A primer family")
    atac_index = graph.input("atac_index", "Single Index Plate N Set A, PN-3000427",
                             MaterialKind.OLIGO, state=index_pattern, source=atac_index_source)
    atac_common = graph.input("atac_common_primer", "CG000209 SI-PCR Primer B",
                             MaterialKind.OLIGO, source=atac_index_source)
    atac_mix = graph.input("atac_index_amp_mix", "CG000209 Amp Mix polymerase contribution",
                           MaterialKind.CATALYST, source=atac_index_source)
    indexed_atac = graph.product("atac_indexed_pool", "Index PCR product before size selection",
                                 MaterialKind.MOLECULAR, state=atac_final, inferred=True)
    graph.react("atac_index_pcr", "Amplify and index the parent ATAC library per CG000209 Rev F §4.1",
                StepKind.PCR, ((atac, InputRole.TEMPLATE), (atac_index, InputRole.STRUCTURAL),
                               (atac_common, InputRole.STRUCTURAL), (atac_mix, InputRole.CATALYST)),
                (indexed_atac,), source=atac_index_source,
                geometry=PCRGeometry.unavailable(
                    atac.state, reason="The guide specifies the primer families and sample index addition. "
                    "The chosen study well members and native primer contacts remain unassigned."))
    cleanup_source = "10x CG000209 Rev F, §4.2, Post Sample Index Double Sided Size Selection"
    first_beads = graph.input("atac_first_spri", "First SPRIselect addition",
                              MaterialKind.SELECTION, source=cleanup_source)
    supernatant = graph.product("atac_selected_supernatant", "Transferred first-stage supernatant",
                                MaterialKind.MOLECULAR, state=indexed_atac.state)
    excluded_pellet = graph.product("atac_first_pellet", "First-stage beads outside the transfer",
                                    MaterialKind.WASTE)
    graph.react("atac_first_size_cut", "Transfer the first SPRIselect supernatant to a new tube",
                StepKind.SELECTION, ((indexed_atac, InputRole.TEMPLATE), (first_beads, InputRole.SELECTION)),
                (supernatant, excluded_pellet), changes_molecule=False, source=cleanup_source)
    graph.discard(excluded_pellet, "The transferred supernatant carries the selected library fraction.")
    second_beads = graph.input("atac_second_spri", "Second SPRIselect addition to the transferred fraction",
                               MaterialKind.SELECTION, source=cleanup_source)
    elution = graph.input("atac_elution_buffer", "Buffer EB for release from the washed second pellet",
                           MaterialKind.CONDITION, source=cleanup_source)
    rejected = graph.product("atac_second_waste", "Second-stage supernatant and wash fractions",
                             MaterialKind.WASTE)
    graph.react("atac_second_size_cut", "Capture, wash and elute the library from the second pellet",
                StepKind.CLEANUP, ((supernatant, InputRole.TEMPLATE), (second_beads, InputRole.SELECTION),
                                   (elution, InputRole.CONDITION)),
                (atac_library, rejected), changes_molecule=False, source=cleanup_source)
    graph.discard(rejected, "The second pellet provides the recovered parent ATAC library.")
    graph.declare_reviewed_scope(("atac_index", "atac_common_primer", "atac_index_amp_mix",
                                  "atac_index_pcr"), atac_index_source)
    graph.declare_reviewed_scope(("atac_first_spri", "atac_first_size_cut", "atac_second_spri",
                                  "atac_elution_buffer", "atac_second_size_cut", "atac_library"),
                                 cleanup_source)
    graph.sequence(atac_library, SequencingPlan(read_lengths=READ_LENGTHS,
                   acquired_roles=ACQUIRED_ROLES, limitation="Parent scATAC i5 identifies cells. "
                   "Plate N Set A i7 identifies samples. Exact occupied primer sites remain open."))
    nested_forward = graph.input("nested_forward", "P5 primer", MaterialKind.OLIGO,
                                 state=single("P5", (Segment("P5", P5),)))
    nested_primer = Scene()
    nested_primer.strand(
        "molecule", [Segment("published nested handle", NESTED_HANDLE),
                     role("unassigned locus-specific annealing segment")],
        label="GoT-ChA_nested", mod5="/5BiosG/",
    )
    nested_reverse = graph.input(
        "nested_reverse",
        "Biotinylated GoT-ChA_nested with partial TruSeq Small RNA Read 2 handle",
        MaterialKind.OLIGO, state=nested_primer)
    nested_polymerase = graph.input("nested_polymerase", "target PCR polymerase",
                                    MaterialKind.CATALYST)
    enriched = graph.product("enriched_target", "biotinylated variant-spanning genotype amplicon",
                             MaterialKind.MOLECULAR,
                             state=NESTED_AMPLICON, inferred=True)
    graph.react("nested_pcr", "INFERRED end placement — hemi-nested PCR with P5 and biotinylated GoT-ChA_nested", StepKind.PCR,
                ((target, InputRole.TEMPLATE), (nested_forward, InputRole.STRUCTURAL),
                 (nested_reverse, InputRole.STRUCTURAL),
                 (nested_polymerase, InputRole.CATALYST)), (enriched,),
                geometry=PCRGeometry.unavailable(
                    target.state, reason="The aliquot contains ATAC and target-locus products. "
                    "The Methods specify the P5 handle and the nested primer’s biotinylated "
                    "5′ tail. The drawn founder lacks strand-specific P5 and locus registers."))
    spri = graph.input("nested_spri", "1.2X SPRIselect", MaterialKind.CONDITION)
    purified = graph.product("purified_target", "SPRI-purified biotinylated amplicon",
                             MaterialKind.MOLECULAR, state=enriched.state)
    spri_waste = graph.product("nested_spri_waste", "material not retained by 1.2X SPRIselect",
                               MaterialKind.WASTE)
    graph.react("nested_spri_cleanup", "1.2X SPRIselect clean-up", StepKind.CLEANUP,
                ((enriched, InputRole.TEMPLATE), (spri, InputRole.CONDITION)),
                (purified, spri_waste), changes_molecule=False)
    graph.discard(spri_waste, "removed by 1.2X SPRIselect clean-up")
    capture_source = source + " Methods, scATAC-seq with GoT-ChA, genotype library construction"
    beads = graph.input("streptavidin", "Dynabeads M-280 Streptavidin stock", MaterialKind.MOLECULAR)
    sspe = graph.input("streptavidin_sspe", "1× SSPE", MaterialKind.CONDITION)
    ready_beads = graph.product("prepared_streptavidin_beads", "M-280 beads after three SSPE washes",
                                MaterialKind.SELECTION)
    prep_waste = graph.product("streptavidin_prep_waste", "Removed bead-preparation wash liquids",
                                MaterialKind.WASTE)
    graph.react("prepare_streptavidin", "Wash the M-280 bead stock three times with SSPE",
                StepKind.CLEANUP, ((beads, InputRole.TEMPLATE), (sspe, InputRole.CONDITION)),
                (ready_beads, prep_waste), changes_molecule=False, source=capture_source)
    graph.discard(prep_waste, "Removed before the prepared beads meet the DNA.")
    bound = graph.product("bound_target", "Streptavidin-bound genotype amplicon",
                          MaterialKind.MOLECULAR, state=enriched.state)
    uncaptured = graph.product("uncaptured_target", "Separated capture supernatant",
                               MaterialKind.WASTE)
    graph.react("capture", "Bind biotinylated amplicons to prepared M-280 beads for 15 min",
                StepKind.AFFINITY_CAPTURE,
                ((purified, InputRole.TEMPLATE), (ready_beads, InputRole.SELECTION)),
                (bound, uncaptured), source=capture_source)
    graph.discard(uncaptured, "Capture supernatant leaves the retained bead preparation.")
    post_capture = graph.input("streptavidin_tris_water", "10 mM Tris-HCl and resuspension water",
                               MaterialKind.CONDITION)
    captured = graph.product("captured_target", "Washed genotype amplicon beads resuspended in water",
                             MaterialKind.MOLECULAR, state=enriched.state)
    wash_waste = graph.product("streptavidin_sample_waste", "Removed SSPE and Tris wash liquids",
                               MaterialKind.WASTE)
    graph.react("wash_captured_target", "Wash the captured DNA twice in SSPE and once in Tris, then resuspend",
                StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (sspe, InputRole.CONDITION),
                                   (post_capture, InputRole.CONDITION)),
                (captured, wash_waste), changes_molecule=False, source=capture_source)
    graph.discard(wash_waste, "Removed before on-bead indexing PCR.")
    reviewed.extend(("nested_forward", "nested_reverse", "nested_polymerase",
                     "nested_pcr", "nested_spri", "nested_spri_cleanup", "purified_target",
                     "nested_spri_waste", "streptavidin", "streptavidin_sspe",
                     "prepare_streptavidin", "capture", "streptavidin_tris_water", "wash_captured_target"))
    index_forward = graph.input("genotype_forward", "P5 primer", MaterialKind.OLIGO,
                                state=single("P5", (Segment("P5", P5),)))
    index_reverse = graph.input(
        "genotype_reverse", "RPI-X indexing primer", MaterialKind.OLIGO,
        state=single("RPI-X", (
            Segment("P7", illumina.P7),
            Segment("sample index", RPI_X_INDEX, "idx", placeholder=True,
                    feature=feature("sample_index", "sample_index", "unknown")),
            Segment("RPI-X 3′ handle", RPI_X_3PRIME))))
    index_polymerase = graph.input("genotype_polymerase", "indexing PCR polymerase",
                                   MaterialKind.CATALYST)
    library = graph.product("genotype_library", "GoT-ChA genotype sequencing library",
                            MaterialKind.LIBRARY, state=final)
    graph.react("genotype_pcr", "INFERRED end placement — on-bead indexing PCR with P5 and RPI-X, 6–10 cycles", StepKind.PCR,
                ((captured, InputRole.TEMPLATE), (index_forward, InputRole.STRUCTURAL),
                 (index_reverse, InputRole.STRUCTURAL), (index_polymerase, InputRole.CATALYST)),
                (library,), geometry=INDEX_PCR)
    graph.sequence(library, SequencingPlan(read_lengths=READ_LENGTHS,
                   acquired_roles=ACQUIRED_ROLES, limitation=d.endpoint))
    reviewed.extend(("genotype_forward", "genotype_reverse", "genotype_polymerase",
                     "genotype_pcr", "genotype_library"))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def protocol_graph():
    d = DEFINITION
    final = FINAL_LIBRARY
    primers = SEQ_PRIMERS
    key = 'got-cha'
    return _gotcha_graph(d, final)

def _gotcha():
    return chain(population_state('single-cell ATAC reaction',(role("tagmented accessible DNA"),),(role("target genomic locus"),)), (
        ("Add GoT-ChA_R1N and GoT-ChA_Rev to the in-droplet barcoding PCR",
         population_state('barcoded ATAC and target molecules',(CELL,role("ordinary accessible-chromatin fragments"),),(CELL,role("target-locus amplicon"),)),
         "GoT-ChA_R1N carries the Read 1N handle, so the gel-bead barcode primer can extend the exponentially amplified locus product with the same cell barcode as the linearly barcoded ATAC fragments."),
        ("Take 5 µL of the post-GEM eluate; hemi-nested PCR with P5 and biotinylated GoT-ChA_nested",
         molecule("enriched genotype amplicon", (CELL, role("variant-spanning genomic insert"),
                                                  role("biotinylated nested end"))),
         "15 cycles; GoT-ChA_nested binds at least 100 bp downstream of GoT-ChA_R1N in reverse orientation and adds a partial TruSeq Small RNA Read 2 handle. A 1.2X SPRIselect clean-up follows."),
        ("M-280 streptavidin pull-down, then on-bead P5/RPI-X indexing PCR (6–10 cycles)",
         molecule("GoT-ChA library", (role("P5 / Read 1 end"), CELL,
                                       role("variant-spanning insert"), SAMPLE,
                                       role("Read 2 / P7 end"))),
         "RPI-X adds the user-defined 8-nt sample index and P7; the genotype library is joined to the parent scATAC library computationally by cell barcode."),
    ))

d = DEFINITION
FINAL_LIBRARY = Construct([
    P5_END, *TARGET_BODY,
    Segment("copied RPI-X handle", revcomp(RPI_X_3PRIME), "r2", inferred=True),
    SAMPLE,
    Segment("copied P7 end", revcomp(illumina.P7), "p7", inferred=True),
], name="GoT-ChA genotype library with conserved ends")
SPEC = SimpleNamespace(
    TITLE=d.title,
    NOTES=d.notes,
    SOURCE=f'Defining source: <a href="https://doi.org/{d.doi}">{d.citation}</a> (published version of bioRxiv <a href="https://doi.org/10.1101/2022.05.11.491515">10.1101/2022.05.11.491515</a>).',
    SUMMARY=d.summary,
    CAVEAT=CAVEAT,
    FINAL_LIBRARY=FINAL_LIBRARY,
    SEQ_PRIMERS=(),
    FINAL_CAPTION=d.endpoint,
    SEQUENCING_INTRO=d.endpoint,
    READ_LENGTHS=READ_LENGTHS,
    READ_SPECS=(
        sp.read_spec("Read 1", 50, "Read 1N target-locus sequence", "extract"),
        sp.read_spec("Index 1 (i7)", 8, "RPI-X sample index", "demultiplex"),
        sp.read_spec("Index 2 (i5)", 16, "10x cell barcode", "extract"),
        sp.read_spec("Read 2", 50, "variant-spanning sequence from Read 2N", "extract"),
    ),
    SEQUENCING_ENDING=d.endpoint,
    SEQUENCING_UNAVAILABLE="Target panels, pool barcodes and kit revisions vary; the defining source establishes the read roles, while this page does not invent a universal primer sequence.",
    workflow=_gotcha,
    oligos=lambda: (
        "<b>GoT-ChA_R1N</b> (Methods) — 5′-TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG-[20–22-bp locus specific]-3′",
        "<b>GoT-ChA_Rev</b> (Supplementary Table 1) — 5′-AGCAAGTGAGAAGCATCGTGTC-[20–22-bp locus specific]-3′; Methods single-target text gives only the locus portion",
        "<b>GoT-ChA_nested</b> (Methods) — 5′-/5BiosG/CCTTGGCACCCGAGAATTCCA-[20–22-bp locus specific]-3′",
        "<b>P5</b> (Methods) — 5′-AATGATACGGCGACCACCGAGATCTACAC-3′",
        "<b>RPI-X</b> (Methods) — 5′-CAAGCAGAAGACGGCATACGAGATXXXXXXXXGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA-3′; X is the user-defined sample index",
        "<b>JAK2-V617 example</b> (Supplementary Table 1, IDT format) — GoT-ChA_R1 TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGTGATGGCAGTTGCAGGTCC*A*T*A; GoT-ChA_Rev AGCAAGTGAGAAGCATCGTGTCACACTGACACCTAGCTGTGA*T*C*C; GoT-ChA_nested /5BiosG/CCTTGGCACCCGAGAATTCCAAAAGCCTGTAGTTTTACTTACTCTCG (* phosphorothioate)",
    ),
)
SPEC.protocol_graph = protocol_graph
globals().update(vars(SPEC))


def render_page():
    from batch_page import oligo_rows
    from chemdraw import protocol_graph_panels
    from page import head, info
    from protocol_views import assemble_page

    graph = protocol_graph()
    return assemble_page(graph, (
        head(TITLE),
        '<main class="wrap" data-protocol-complete="true"><h1>GoT-ChA</h1>',
        f'<p><a href="{NOTES}">Research notes</a> · '
        f'<a href="https://doi.org/{d.doi}">{d.citation}</a></p>',
        '<p>GoT-ChA links somatic genotypes to chromatin accessibility in primary '
        'human samples. Two sequencing libraries share a 10x barcode for each nucleus.</p>',
        '<h2>Sequencing readout</h2>',
        '<p>Both libraries use NovaSeq 6000. The paired genomic reads span the '
        'target locus in GoT-ChA and the accessible fragment in the parent ATAC library. '
        'Target primer placement determines which mate covers the variant.</p>',
        sp.read_spec_table(READ_SPECS,
                           'GoT-ChA uses an RPI-X sample index. The parent ATAC library '
                           'uses a Plate N Set A sample index at i7. The 16-base i5 read '
                           'identifies the same cell in both libraries.'),
        info('Exact sequencing-primer landing sites and sample index members remain unassigned.'),
        '<h2>From barcoded DNA to the two libraries</h2>',
        '<p>The in-droplet reaction barcodes both ATAC fragments and targeted DNA. '
        'The recovered mixture supplies separate aliquots for ATAC indexing and target enrichment.</p>',
        '<div class="caveat">The Methods and Supplementary Table 1 disagree on the '
        'single-target GoT-ChA_Rev handle and the printed P5 length. The drawing '
        'leaves the first handle open and uses the 29-base Methods P5.</div>',
        protocol_graph_panels(
            graph, first_view=(("genotype_library", "post_gem_eluate"),
                               ("atac_library", "post_gem_eluate")),
            collapse_precursors=True),
        '<details><summary>Oligo orders and source details</summary>',
        info(CAVEAT), '<seq>', *oligo_rows(oligos()), '</seq>', '</details>',
        '</main>',
    ))
