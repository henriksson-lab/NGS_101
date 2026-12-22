"""Protocol-owned source, oligos, molecular workflow and reaction graph."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role
from illumina import P5, P7, TRUSEQ_READ2
from seqprimers import custom



TITLE = 'RiboMethSeq (Illumina) — 2′-O-methylation by protected cleavage'
NOTES = '01_ribomethseq.html'
SOURCE = 'Marchand et al., Nucleic Acids Research (2016), <a href="https://doi.org/10.1093/nar/gkw547">doi:10.1093/nar/gkw547</a>; original Ion Torrent method (not drawn): Birkedal et al., Angewandte Chemie (2015), <a href="https://doi.org/10.1002/anie.201408362">doi:10.1002/anie.201408362</a>.'
SUMMARY = 'Partial alkaline hydrolysis avoids phosphodiester bonds immediately 3′ of 2′-O-methylated riboses; depletion of mapped fragment ends identifies and quantifies Nm sites.'
KIT_MANUAL = 'https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf?rev=d0964a2e637843b1afcb9f7d666d07b2'
KIT_ADAPTER_SOURCE = 'NEB E7330S/L manual v9.0_07/25, §§1–3 and p. 20'
KIT_PCR_SOURCE = 'NEB E7330S/L manual v9.0_07/25, §§4–6 and p. 20'
SR_ADAPTER_BASES = 'AGATCGGAAGAGCACACGTCT'
SR_ADAPTER5_RNA = 'GUUCAGAGUUCUACAGUCCGACGAUC'
SR_ADAPTER5_DNA = SR_ADAPTER5_RNA.replace('U', 'T')
SR_RT_PRIMER = 'AGACGTGTGCTCTTCCGATCT'
FORWARD_FOOTPRINT = SR_ADAPTER5_DNA[:21]
SAMPLE_INDEX = Segment('i7 sample index', 'N' * 6, 'cbc', placeholder=True, inferred=True,
                       feature=feature('ribomethseq.sample_index', 'sample_index', 'fixed'))
SR_PRIMER = Construct((
    Segment('P5', P5, 'p5', inferred=True),
    Segment('SR PCR primer contact', FORWARD_FOOTPRINT, inferred=True),
), name='NEBNext SR PCR primer')
INDEX_PRIMER = Construct((
    Segment('P7', P7, 'p7', inferred=True),
    SAMPLE_INDEX,
    Segment('Indexed PCR primer arm', TRUSEQ_READ2, inferred=True),
), name='NEBNext indexed PCR primer family')
READ1 = custom('Read 1', 'Inferred 5′ SR adapter footprint', SR_ADAPTER5_DNA,
               KIT_PCR_SOURCE, 'The study’s full loaded sequencing primer is unassigned.')
READ2 = custom('Read 2', 'Inferred 3′ SR adapter footprint', SR_RT_PRIMER,
               KIT_PCR_SOURCE, 'The study’s full loaded sequencing primer is unassigned.')

CAVEAT = (f'The selected E7330S route uses <a href="{KIT_MANUAL}#page=20">the NEB manual v9.0_07/25</a> '
          'as evidence for the ligation, RT and PCR geometry. The historical kit revision and per-sample '
          'allocations between E7330S and the stated Illumina alternative remain open.')
ION_REFERENCE = ('This page documents the 2016 Marchand Illumina implementation (NEBNext Small RNA library), which is its defining source. The original 2015 Birkedal RiboMethSeq protocol is a distinct earlier Ion Torrent implementation and is not drawn; nothing below is transferred onto the drawn construct. '
          'The published Birkedal Experimental Section and Figure 1 confirm the original yeast Ion Torrent route. Its Wiley Supporting Information covers the corresponding library workup. '
          'According to that SI (Materials and Methods, pp. S3–S5; Figure S4), RNA at 1 µg/µl was mixed with an equal volume of 100 mM Na₂CO₃ pH 9.0 and heated at 90 °C for 1–10 min; 20–40-nt fragments were excised from a 10% denaturing gel and eluted near neutral pH to keep their 2′,3′-cyclic phosphates. '
          'Fragments (5′-OH, 2′,3′-cyclic phosphate) were cloned with a kinase-dead Arabidopsis tRNA ligase (AtRNL S701A, “AtRNLΔPNK”): first a T4 PNK-phosphorylated 3′ RNA adaptor corresponding to the Ion Torrent A sequence with a 4-nt barcode (CR30 5′-CGCACUGAGUCGGAG or CR35 5′-CGAGCUGAGUCGGAG; 30 °C 1 h), then one T4 PNK reaction to phosphorylate the ligation product and remove cyclic phosphates of unligated fragments, gel purification, ligation of an in vitro transcribed, HDV-ribozyme-cleaved 5′ adaptor (P1 IVT, 5′-triphosphate, 43 nt, 2′,3′-cyclic phosphate end), gel purification, FastAP removal of the junction 2′-phosphates, and reverse transcription with a short Ion A primer carrying barcode #1 (CGCA); libraries went to emulsion PCR and Ion Torrent/Proton sequencing (250 or 500 flows). '
          'Marchand Table S4 summarises this as “no end repair” with direct ligation to 5′-OH/>P fragments; the SI shows that no repair precedes the first ligation, but T4 PNK and FastAP treatments occur between and after the ligations. '
          'Source inconsistency within the Birkedal SI: the P1 IVT adaptor is printed as 5′-GGCCACUACGCCUCCGCUUUCCUCUCUAUGGGCAGUCGG<b>T</b>GAU>P (p. S4, adaptor construction) and as …GGCAGUCGG<b>U</b>GAU>P (p. S4, library construction); as an in vitro transcript of the printed T7 template the RNA residue is U, so the T is read as a typographical DNA letter. The RT primer bases are not printed. '
          'GEO series <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54655">GSE54655</a> (PMID 25417815) records the Ion Torrent study preparation. For example, the wt_LSU sample GSM1321380 (SRX462597) reports an Ion Torrent PGM instrument. Table S2 governs the separate Illumina SR50 and PE75 plans.')
SR50_UNASSIGNED_LIBRARY = Construct((
    role('Unassigned left library arm'), role('hydrolysis-end cDNA'),
    role('sample index', tag='cbc', molecular_feature=feature('sample_index', 'sample_index', 'unknown')),
    role('Unassigned right library arm'),
), name='Source-limited library for the independent SR50 sample')
FRAGMENT = role('Cleavage-end insert')

def oligos():
    return (
        '3′ SR adapter: 5′-rApp' + SR_ADAPTER_BASES + '-NH2-3′',
        '5′ SR adapter: 5′-' + ''.join('r' + base for base in SR_ADAPTER5_RNA) + '-3′',
        'SR RT primer: 5′-' + SR_RT_PRIMER + '-3′',
        'SR PCR primer: 5′-' + SR_PRIMER.top()[:-1] + '*' + SR_PRIMER.top()[-1] + '-3′',
        'Indexed PCR primer family: 5′-' + INDEX_PRIMER.top()[:-1] + '*' + INDEX_PRIMER.top()[-1] + '-3′',
        '* denotes a phosphorothioate bond. NNNNNN represents the reference index slot. '
        'The manual’s bundled Index 1 is CGTGAT in the ordered strand and ATCACG in the index read.',
    )


def sr_adapter():
    return Segment('E7330 3′ SR adapter', SR_ADAPTER_BASES, inferred=True)

def first_strand_reference(retained_adapter, retained_primer):
    return Construct((
        retained_primer,
        FRAGMENT,
        Segment('Copied 5′ SR adapter', revcomp(retained_adapter.top), inferred=True),
    ), name='Conditional full-length E7330S first strand')


def library_from_pcr(first_strand, retained_adapter):
    forward = PrimerExtension(
        first_strand, SR_PRIMER, len(FORWARD_FOOTPRINT),
        'The SR primer supplies P5 and copies the remainder of the 5′ adapter and the RNA-derived insert.')
    indexed = PrimerExtension(
        forward.product('SR-primer daughter'), INDEX_PRIMER, len(SR_RT_PRIMER),
        'The indexed primer binds the copied RT-primer interval and adds the i7 slot and P7.')
    library = Construct((
        SR_PRIMER.segments[0],
        Segment('5′ SR adapter copy', retained_adapter.top.replace('U', 'T'), 'r1', inferred=True),
        FRAGMENT,
        Segment('3′ SR adapter copy', SR_ADAPTER_BASES, 'r2', inferred=True),
        Segment('Indexed PCR arm extension', revcomp(TRUSEQ_READ2[:-len(SR_RT_PRIMER)]), inferred=True),
        *complement_segments(INDEX_PRIMER.segments[:2], suffix=' copy'),
    ), name='Inferred E7330S RiboMethSeq duplex')
    reciprocal = Construct(complement_segments(indexed.product().segments))
    if not PrimerExtension.matches_reference(reciprocal, library):
        raise ValueError('The reciprocal E7330S primer extensions must account for the final library')
    return library, forward, indexed


def sr_ligation_scene(*, ligated=False):
    sc = Scene()
    if ligated:
        fragment = FRAGMENT
        sc.strand('tagged RNA', [fragment, sr_adapter()], mod5='P', mod3='NH₂')
        sc.junction('tagged RNA', fragment.name, 'E7330 3′ SR adapter', text='Direct RNA–adapter junction')
    else:
        sc.strand('donor', [sr_adapter()], mod5='App', mod3='NH₂')
        sc.ligation_end('donor', 'E7330 3′ SR adapter', kind='single-strand',
                        polarity='5-prime', owner='adapter', text='Preadenylated 5′ donor in E7330S manual')
    return sc



def later_kit_ligation_state(*, dual=False, excess=False):
    """E7330S reference state after RT-primer annealing, before or after 5′ ligation."""
    view = Scene()
    fragment = FRAGMENT
    tag3 = sr_adapter()
    tag5 = Segment('E7330 5′ SR adapter', SR_ADAPTER5_RNA, inferred=True)
    primer = Segment('E7330 RT primer', SR_RT_PRIMER, inferred=True)
    parts = [tag5, fragment, tag3] if dual else [fragment, tag3]
    view.strand('RNA', parts, label='Selected RNA with annealed RT primer',
                mod5='' if dual else 'P', mod3='NH₂')
    view.anneal('RT primer', (primer,), to='RNA', pair=(primer.name, tag3.name),
                label='Kit-reference RT primer')
    if excess:
        view.strand('free 3′ adapters', (tag3,), label='Surplus 3′ adapter', mod5='rApp', mod3='NH₂')
        view.anneal('blocking RT primer', (primer,), to='free 3′ adapters',
                    pair=(primer.name, tag3.name), label='RT primer sequesters surplus adapter')
    view.junction('RNA', fragment.name, tag3.name, text='Sealed 3′ adapter junction')
    if dual:
        view.junction('RNA', tag5.name, fragment.name, text='Sealed 5′ adapter junction')
    else:
        view.ligation_end('RNA', fragment.name, kind='single-strand', polarity='5-prime',
                          owner='substrate', text='Repaired RNA 5′ phosphate')
    return view

M16 = "Marchand2016 PMC5027498 Methods RNA fragmentation/End repair/Library preparation/Sequencing, lines62–80"
RUN_SOURCE = "Marchand2016 Supplementary Table S2, File008.doc.txt Table S2 run-type key and rows1–4"


def _column_cleanup(graph, current):
    column = graph.input("minelute_condition", "RNeasy MinElute; 675 µL 96% ethanol binding; 10 µL water elution",
                         MaterialKind.SELECTION, source=M16)
    kept = graph.product("minelute_product", "column-purified 5′-P/3′-OH RNA", MaterialKind.MOLECULAR, state=current.state)
    waste = graph.product("minelute_waste", "column flow-through and washes", MaterialKind.WASTE)
    graph.react("minelute", "Purify repaired RNA on RNeasy MinElute", StepKind.CLEANUP,
                ((current, InputRole.TEMPLATE), (column, InputRole.SELECTION)), (kept, waste), changes_molecule=False)
    graph.discard(waste, "physically removed in the column flow-through and washes")
    return kept


def protocol_graph() -> ProtocolGraph:
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    rna = graph.input("input", "Purified S. cerevisiae rRNA (Table S2 sample 2; exact input mass unassigned)", MaterialKind.BIOLOGICAL,
                      state=molecule("source RNA", (role("RNA with 2′-O-methylated sites"),)), primary=True)
    hydrolysis = graph.input("hydrolyse_condition", "50 mM bicarbonate pH9.2, 95 °C 4–10 min (drawn alkaline branch)",
                             MaterialKind.CONDITION, source=M16)
    fragments = graph.product("hydrolyse_product", "alkaline RNA fragments, 30–200 nt distribution", MaterialKind.MOLECULAR,
                              state=molecule("hydrolysis fragments", (role("5′ OH"), role("RNA fragment"), role("phosphate/cyclic-phosphate 3′ end"))))
    graph.react("hydrolyse", "Partially hydrolyse RNA under alkaline conditions", StepKind.CHEMICAL_CONVERSION,
                ((rna, InputRole.TEMPLATE), (hydrolysis, InputRole.CONDITION)), (fragments,))
    precipitation = graph.input("hydrolysis_precip_condition",
                                 "Ethanol and sodium acetate precipitation with GlycoBlue carrier",
                                 MaterialKind.SELECTION, source=M16)
    pellet = graph.product("hydrolysis_precip_product", "Pelleted RNA fragments with carrier",
                           MaterialKind.MOLECULAR, state=fragments.state)
    supernatant = graph.product("hydrolysis_precip_waste", "Removed precipitation supernatant",
                                MaterialKind.WASTE)
    graph.react("hydrolysis_precip", "Stop hydrolysis by ethanol precipitation and pellet the RNA",
                StepKind.CLEANUP, ((fragments, InputRole.TEMPLATE),
                                   (precipitation, InputRole.SELECTION)),
                (pellet, supernatant), changes_molecule=False)
    graph.discard(supernatant, "Removed after pelleting the RNA fragments.")
    wash_ethanol = graph.input("hydrolysis_wash_ethanol", "80% ethanol",
                               MaterialKind.CONDITION, source=M16)
    washed = graph.product("hydrolysis_washed_rna", "Washed RNA pellet", MaterialKind.MOLECULAR,
                           state=fragments.state)
    wash_waste = graph.product("hydrolysis_wash_waste", "Removed ethanol wash", MaterialKind.WASTE)
    graph.react("wash_rna_pellet", "Wash the RNA pellet in ethanol", StepKind.CLEANUP,
                ((pellet, InputRole.TEMPLATE), (wash_ethanol, InputRole.CONDITION)),
                (washed, wash_waste), changes_molecule=False)
    graph.discard(wash_waste, "Removed after washing the RNA pellet.")
    water = graph.input("hydrolysis_resuspend_water", "Nuclease-free water",
                        MaterialKind.CONDITION, source=M16)
    recovered = graph.product("hydrolysis_resuspended_rna", "Resuspended RNA fragments",
                              MaterialKind.MOLECULAR, state=fragments.state)
    graph.react("resuspend_rna", "Resuspend the washed RNA before end repair", StepKind.GENERIC,
                ((washed, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
                (recovered,), changes_molecule=False)
    phosphatase = graph.input("dephosphorylate_enzyme", "5 U Antarctic phosphatase; 37 °C 30 min",
                              MaterialKind.CATALYST, source=M16)
    dephosphorylated = graph.product("dephosphorylate_product", "3′-dephosphorylated RNA", MaterialKind.MOLECULAR,
                                     state=molecule("RNA after phosphatase", (role("5′ OH"), role("RNA fragment"), role("3′ OH"))))
    graph.react("dephosphorylate", "Remove RNA 3′ phosphates without gel purification", StepKind.DEPHOSPHORYLATION,
                ((recovered, InputRole.TEMPLATE), (phosphatase, InputRole.CATALYST)), (dephosphorylated,))
    heat = graph.input("phosphatase_inactivation_condition", "70 °C for 5 min",
                       MaterialKind.CONDITION, source=M16)
    inactivated = graph.product("phosphatase_inactivated", "3′-dephosphorylated RNA after phosphatase inactivation",
                                MaterialKind.MOLECULAR, state=dephosphorylated.state)
    graph.react("inactivate_phosphatase", "Heat-inactivate Antarctic phosphatase", StepKind.THERMAL_TREATMENT,
                ((dephosphorylated, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (inactivated,), changes_molecule=False)
    kinase = graph.input("phosphorylate_enzyme", "T4 PNK; 37 °C 1 h", MaterialKind.CATALYST, source=M16)
    atp = graph.input("phosphorylate_atp", "ATP phosphate donor", MaterialKind.MOLECULAR, source=M16)
    repaired = graph.product("phosphorylate_product", "5′-phosphorylated/3′-OH RNA", MaterialKind.MOLECULAR,
                             state=molecule("ligation-ready RNA fragment", (role("5′ phosphate"), role("RNA fragment"), role("3′ OH"))))
    graph.react("phosphorylate", "Phosphorylate RNA 5′ ends", StepKind.PHOSPHORYLATION,
                ((inactivated, InputRole.TEMPLATE), (kinase, InputRole.CATALYST),
                 (atp, InputRole.STRUCTURAL)), (repaired,))
    purified = _column_cleanup(graph, repaired)
    adapter3 = graph.input("ligate_3_adapter", "E7330S 3′ adapter inferred from vendor catalogue number",
                           MaterialKind.ADAPTER, state=sr_ligation_scene(), inferred=True, source=KIT_ADAPTER_SOURCE)
    ligase3 = graph.input("ligate_3_ligase", "E7330S 3′ Ligation Enzyme Mix in the vendor reference",
                          MaterialKind.CATALYST, source=KIT_ADAPTER_SOURCE, inferred=True)
    rna3 = graph.product("ligate_3_product", "3′-adapter-ligated hydrolysis RNA", MaterialKind.MOLECULAR,
                         state=sr_ligation_scene(ligated=True))
    graph.react("ligate_3", "INFERRED — E7330S 3′ adapter sequence in direct RNA-end ligation", StepKind.LIGATION,
                ((purified, InputRole.TEMPLATE), (adapter3, InputRole.STRUCTURAL), (ligase3, InputRole.CATALYST)), (rna3,),
                geometry=AdapterLigationGeometry.known("single-strand", purified.state, adapter3.state,
                    statement="RNA 3′-OH and 5′-preadenylated donor. Donor sequence and 3′ block inferred for the historical kit."))
    rt_primer = graph.input(
        "rt_primer", "E7330S RT primer, inferred from the current vendor revision",
        MaterialKind.OLIGO, state=Construct([Segment("E7330 SR RT primer", SR_RT_PRIMER, inferred=True)]),
        source=KIT_ADAPTER_SOURCE, inferred=True)
    primed = graph.product("rt_primed_ligation_pool",
                           "3′-tagged RNA and excess 3′ adapters exposed to the RT primer",
                           MaterialKind.MOLECULAR, state=later_kit_ligation_state(excess=True), inferred=True)
    graph.react("anneal_rt_primer", "INFERRED — anneal RT primer before adding the 5′ adapter",
                StepKind.HYBRIDIZATION, ((rna3, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL)),
                (primed,), source=KIT_ADAPTER_SOURCE)
    adapter5_view = Scene()
    adapter5_segment = Segment("E7330 5′ SR adapter", SR_ADAPTER5_RNA, inferred=True)
    adapter5_view.strand("adapter", (adapter5_segment,), label="Vendor-reference RNA adapter", mod3="OH")
    adapter5_view.ligation_end("adapter", adapter5_segment.name, kind="single-strand",
                               polarity="3-prime", owner="adapter", text="Ligating RNA 3′ hydroxyl")
    adapter5 = graph.input("ligate_5_adapter", "E7330S 5′ SR RNA adapter from the current manual",
                           MaterialKind.ADAPTER, state=adapter5_view,
                           source=KIT_ADAPTER_SOURCE, inferred=True)
    ligase5 = graph.input("ligate_5_ligase", "Kit-reference T4 RNA ligase 1 contribution",
                           MaterialKind.CATALYST, source=KIT_ADAPTER_SOURCE)
    rna5 = graph.product("ligate_5_product", "Dual-adapter RNA preserving hydrolysis endpoints",
                         MaterialKind.MOLECULAR, state=later_kit_ligation_state(dual=True),
                         inferred=True)
    graph.react("ligate_5", "INFERRED — ligate the kit 5′ adapter to the repaired RNA",
                StepKind.LIGATION,
                ((primed, InputRole.TEMPLATE), (adapter5, InputRole.STRUCTURAL), (ligase5, InputRole.CATALYST)),
                (rna5,), geometry=AdapterLigationGeometry.known(
                    "single-strand", primed.state, adapter5.state,
                    statement="The kit-reference RNA adapter 3′ hydroxyl meets the sample RNA 5′ phosphate. "
                              "The exact 2016 reagent order and lot remain open."),
                source=KIT_ADAPTER_SOURCE)
    rt = graph.input("rt_enzyme", "ProtoScript II reverse transcriptase in the vendor reference",
                     MaterialKind.CATALYST, source=KIT_PCR_SOURCE, inferred=True)
    retained_adapter = rna5.state.strands["RNA"].segs[0]
    retained_primer = rna5.state.strands["RT primer"].segs[0]
    copy = first_strand_reference(retained_adapter, retained_primer)
    cdna_view = Scene()
    adapted_rna = rna5.state.strands["RNA"]
    cdna_view.strand("RNA template", adapted_rna.segs, label="Dual-adapter RNA template",
                     mod3=adapted_rna.mod3)
    cdna_view.anneal("cDNA", copy.segments, to="RNA template",
                     pair=(retained_primer.name, "E7330 3′ SR adapter"),
                     unpaired=(FRAGMENT.name,), label=copy.name, mod3="OH")
    cdna_view.note("cDNA", "This example extends through the retained RNA 5′ adapter. "
                   "Historical kit stock and actual RT completion remain unassigned.")
    cdna = graph.product("rt_product", "Hydrolysis-fragment cDNA",
                         MaterialKind.MOLECULAR, state=cdna_view, inferred=True)
    graph.react("rt", "Extend the previously annealed primer on dual-adapter RNA", StepKind.REVERSE_TRANSCRIPTION,
                ((rna5, InputRole.TEMPLATE), (rna5, InputRole.SELF_PRIMER), (rt, InputRole.CATALYST)), (cdna,))
    forward = graph.input("library_forward", "E7330S SR PCR primer in the vendor reference",
                          MaterialKind.OLIGO, state=SR_PRIMER, source=KIT_PCR_SOURCE, inferred=True)
    reverse = graph.input("library_reverse", "E7330S indexed PCR primer family in the vendor reference",
                          MaterialKind.OLIGO, state=INDEX_PRIMER, source=KIT_PCR_SOURCE, inferred=True)
    pcr_reference = KIT_PCR_SOURCE
    stock = graph.input("library_pcr_mix", "LongAmp Taq 2× Master Mix in the vendor reference",
                        MaterialKind.MOLECULAR, inferred=True, source=pcr_reference)
    pol = graph.product("library_polymerase", "Polymerase in the reference master mix",
                        MaterialKind.CATALYST, inferred=True)
    other = graph.product("library_pcr_mix_components", "Other components of the same reference master mix",
                          MaterialKind.MOLECULAR, inferred=True)
    graph.react("library_pcr_mix_roles", "INFERRED — identify co-present master mix roles",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE),), (pol, other),
                changes_molecule=False, source=pcr_reference)
    water = graph.input("library_pcr_water", "Separately added water in the vendor reference",
                        MaterialKind.CONDITION, inferred=True, source=pcr_reference)
    graph.declare_reviewed_scope((stock.id, "library_pcr_mix_roles", water.id), pcr_reference)
    library_construct, sr_contact, index_contact = library_from_pcr(copy, retained_adapter)
    duplex = Scene.duplex(library_construct.segments, label=library_construct.name,
                         unpaired=(FRAGMENT.name + "'",))
    amplified = graph.product("pcr_library", "Inferred indexed E7330S amplicon",
                              MaterialKind.MOLECULAR, state=duplex, inferred=True)
    graph.react("library_pcr", "Amplify the cleaved RNA interval and add the flow-cell ends and index", StepKind.PCR,
                ((cdna, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
                 (pol, InputRole.CATALYST), (other, InputRole.STRUCTURAL), (water, InputRole.CONDITION)),
                (amplified,), geometry=StrandPCRGeometry(
                    cdna.state, (PCRStrandContact("cDNA", forward.id, SR_PRIMER, len(FORWARD_FOOTPRINT)),),
                    "The SR primer binds first-strand cDNA. Its daughter provides the indexing-primer contact."),
                source=KIT_PCR_SOURCE)
    graph.annotate(DetailView(
        'library_pcr', 'INFERRED — E7330S forward contact on the copied 5′ adapter',
        sr_contact.statement + ' This is the v9.0 comparator if the 2016 RT reached the adapter.',
        state=sr_contact.rows()))
    graph.annotate(DetailView(
        'library_pcr', 'INFERRED — E7330S indexed PCR primer on the SR PCR daughter',
        index_contact.statement + ' The manual supplies Index 1 as the included stock and allows '
        'separately supplied alternatives. The study-selected index remains open.',
        state=index_contact.rows()))
    cleanup = graph.input("library_cleanup_conditions", "PCR cleanup and size-selection choice",
                          MaterialKind.SELECTION, source=KIT_PCR_SOURCE, inferred=True)
    library = graph.product("library_pre_run", "Recovered endpoint-preserving duplex",
                            MaterialKind.MOLECULAR, state=amplified.state, inferred=True)
    cleanup_waste = graph.product("library_cleanup_waste", "Material excluded in library workup",
                                  MaterialKind.WASTE, inferred=True)
    graph.react("library_cleanup", "Recover the amplified library for sequencing", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)),
                (library, cleanup_waste), changes_molecule=False, source=KIT_PCR_SOURCE,
                reason="The kit reference describes PCR cleanup and several QC-dependent size-selection "
                       "options. The executed study method and size window remain open.")
    graph.discard(cleanup_waste, "Excluded in library workup. Its composition remains open.")
    sizing = graph.product("library_sizing_aliquot", "Library aliquot for DNA fragment sizing",
                           MaterialKind.QC, state=library.state)
    quantity = graph.product("library_quantification_aliquot", "Library aliquot for concentration measurement",
                             MaterialKind.QC, state=library.state)
    retained = graph.product("retained_library", "Endpoint-preserving library retained for multiplexing",
                             MaterialKind.MOLECULAR, state=library.state)
    graph.react("allocate_library_qc", "Reserve analytical samples and retain production DNA",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),),
                (retained, sizing, quantity), changes_molecule=False, source=M16)
    for name, aliquot, assay, result in (
        ("size", sizing, "Bioanalyzer 2100 High Sensitivity DNA chip", "Library size profile"),
        ("quantify", quantity, "Qubit 2.0 fluorometer", "Library quantity measurement"),
    ):
        instrument = graph.input(name + "_assay", assay, MaterialKind.CONDITION, source=M16)
        measurement = graph.product(name + "_measurement", result, MaterialKind.QC)
        graph.react(name + "_library", result, StepKind.GENERIC,
                    ((aliquot, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                    (measurement,), changes_molecule=False, source=M16)
        graph.mark_terminal(Terminal(measurement.id, Disposition.QC,
                                     "Independent analytical result. The sample volume remains open."))
        graph.declare_reviewed_scope((instrument.id, name + "_library"), M16)
    run_choice = graph.input("run_assignment", "Published run setting / sample-library assignment (Table S2)",
                             MaterialKind.CONDITION, source=RUN_SOURCE)
    pe = graph.product("pe75_pool_input", "Representative library for a MiSeq PE2×75 run",
                       MaterialKind.LIBRARY, state=retained.state)
    sr_source = graph.input("sr50_independent_library", "Separately prepared yeast total-RNA library for HiSeq 1000 (Table S2 sample 4)",
                            MaterialKind.LIBRARY, state=SR50_UNASSIGNED_LIBRARY, source=RUN_SOURCE, primary=True)
    sr = graph.product("sr50_pool_input", "Independently prepared SR50 library assigned to the HiSeq run",
                       MaterialKind.LIBRARY, state=sr_source.state)
    graph.react("assign_sr50_run", "Assign the distinct library to its HiSeq run",
                StepKind.GENERIC, ((sr_source, InputRole.TEMPLATE), (run_choice, InputRole.CONDITION)),
                (sr,), changes_molecule=False, source=RUN_SOURCE)
    graph.declare_reviewed_scope((sr_source.id, "assign_sr50_run"), RUN_SOURCE)
    graph.react("run_variants", "Assign the represented library to its MiSeq run",
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (run_choice, InputRole.CONDITION)),
                (pe,), changes_molecule=False, source=RUN_SOURCE,
                reason="Table S2 assigns the HiSeq library to a distinct preparation, not a division of this stock.")
    for prefix, preparation, instrument, lengths, limitation in (
        ("pe75",pe,"MiSeq",{"Read 1":75,"Read 2":75},
         "The compatible E7330S Read 1 and Read 2 footprints are inferred from the ligated adapters and "
         "the reciprocal PCR copies. The actual stock, index member and index cycles remain open."),
        ("sr50",sr,"HiSeq 1000",{"Read 1":50},
         "Single-end reads support the 5′-end profile. The later analysis paper lists "
         "PRJEB34951 among datasets used for optimization, including the yeast total-RNA "
         "deposit ERR3607378. Its submitted 47.1 bases per spot on average do not identify "
         "the original study's particular run or assign E7330S versus the stated Illumina "
         "alternative. Exact primer landing and index cycles remain open."),
    ):
        peers = graph.input(prefix+"_other_libraries", "Other libraries multiplexed for this source run",
                            MaterialKind.LIBRARY, source=M16)
        pooled = graph.product(prefix + "_pooled", instrument + " multiplexed library",
                               MaterialKind.LIBRARY, state=preparation.state)
        graph.react(prefix+"_pool_for_run", "Pool source libraries for the "+instrument+" run",
                    StepKind.POOL, ((preparation, InputRole.TEMPLATE),(peers, InputRole.TEMPLATE)),
                    (pooled,),changes_molecule=False,source=M16)
        loading = graph.input(prefix + "_loading", instrument + " loading at 8 pM per lane",
                              MaterialKind.CONDITION, source=M16)
        submitted = graph.product("library_" + prefix, instrument + " library submitted for sequencing",
                                  MaterialKind.LIBRARY, state=pooled.state)
        graph.react(prefix + "_load", "Submit the run-specific pool at 8 pM per lane",
                    StepKind.GENERIC, ((pooled, InputRole.TEMPLATE), (loading, InputRole.CONDITION)),
                    (submitted,), changes_molecule=False, source=M16)
        graph.sequence(submitted, SequencingPlan(library=library_construct if prefix == "pe75" else None,
                                                 primers=(READ1, READ2) if prefix == "pe75" else (),
                                                 acquired_roles=tuple(lengths), read_lengths=lengths,
                                                 read_uses=dict.fromkeys(lengths, "include"),
                                                 limitation=limitation))
        graph.declare_reviewed_scope((peers.id, prefix + "_pool_for_run", loading.id,
                                      prefix + "_load", submitted.id), M16)
    graph.declare_reviewed_scope(("input", "hydrolyse_condition", "hydrolyse", "hydrolysis_precip_condition", "hydrolysis_precip",
        "dephosphorylate_enzyme", "dephosphorylate", "phosphatase_inactivation_condition", "inactivate_phosphatase",
        "phosphorylate_enzyme", "phosphorylate", "minelute_condition", "minelute",
        "ligate_3_adapter", "ligate_3_ligase", "ligate_3", "ligate_5_adapter", "ligate_5_ligase", "ligate_5", "rt_primer", "anneal_rt_primer", "rt_enzyme", "rt",
        "library_forward", "library_reverse", "library_polymerase", "library_pcr",
        "library_cleanup_conditions", "library_cleanup",
        "allocate_library_qc", "run_assignment", "run_variants", "pe75_pool_input", "sr50_pool_input"), M16+"; "+RUN_SOURCE+"; "+KIT_ADAPTER_SOURCE)
    graph.declare_reviewed_scope(("hydrolysis_wash_ethanol", "wash_rna_pellet",
                                  "hydrolysis_resuspend_water", "resuspend_rna", "phosphorylate_atp"), M16)
    return graph.require_publishable()
