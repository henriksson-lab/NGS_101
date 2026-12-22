"""Private fCLIP-seq model of gel recovery and the RNA-to-cDNA handoff."""
from copy import deepcopy
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
from illumina import P5, P7, TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5, TRUSEQ_SMALL_RNA_PCR_ARM
from page import head, info
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem, StepKind
from protocol_model import molecule, role
from protocol_views import render_annotations

PAGE_FILE = "fclip-seq.html"
SOURCE = "Kim, Jeong and Kim, doi:10.1016/j.molcel.2017.03.013; reported procedure for GEO GSM2459873 and published Table S5."
TABLE_S5 = "https://ars.els-cdn.com/content/image/1-s2.0-S1097276517302034-mmc6.xlsx"



def prepare_library_rna(graph, transcript):
    ip_source = 'Authors’ HEK293T replicate 1 preparation, GEO GSM2459873, Extraction protocol'
    ip_eluate = graph.input('ip_eluate', 'Recovered HEK293T DROSHA–RNA IP supernatant',
                            MaterialKind.MOLECULAR, primary=True, source=ip_source)
    protease = graph.input('ip_proteinase_k', 'Proteinase K for the recovered IP supernatant',
                           MaterialKind.CATALYST, source=ip_source)
    digest = graph.product('ip_protease_digest', 'Released RNA and remaining proteolysis material',
                           MaterialKind.MOLECULAR, source=ip_source)
    graph.react('digest_ip_protein', 'Release RNA from the immunoprecipitated protein',
                StepKind.DEPROTEINIZATION, ((ip_eluate, InputRole.TEMPLATE),
                                           (protease, InputRole.CATALYST)), (digest,), source=ip_source)
    phenol = graph.input('phenol_workup', 'Phenol extraction', MaterialKind.SELECTION)
    current = graph.product('purified_ip_rna', 'RNA recovered after phenol extraction of the DROSHA IP',
                            MaterialKind.MOLECULAR, source=ip_source)
    removed = graph.product('ip_extract_fractions', 'Excluded IP phenol extraction fractions',
                            MaterialKind.WASTE)
    graph.react('recover_ip_rna', 'Recover RNA from the digested IP supernatant',
                StepKind.CLEANUP, ((digest, InputRole.TEMPLATE), (phenol, InputRole.SELECTION)),
                (current, removed), source=ip_source)
    graph.discard(removed, 'Outside the recovered IP RNA input.')
    graph.declare_reviewed_scope((ip_eluate.id, protease.id, 'digest_ip_protein', 'recover_ip_rna'),
                                 ip_source)
    for key, label, enzyme_label, kind, ends in (
        ('dnase', 'Digest residual DNA', 'Takara DNase I', StepKind.DIGESTION, ('', '')),
        ('phosphatase', 'INFERRED — prepare a dephosphorylated RNA end class',
         'Takara alkaline phosphatase', StepKind.CHEMICAL_CONVERSION, ('OH', 'OH')),
        ('kinase', 'INFERRED — prepare a phosphorylated 5′ RNA end',
         'Takara T4 polynucleotide kinase', StepKind.CHEMICAL_CONVERSION, ('p', 'OH')),
    ):
        enzyme = graph.input(key + '_enzyme', enzyme_label, MaterialKind.CATALYST)
        scene = Scene()
        scene.strand('RNA', (transcript,), mod5=ends[0], mod3=ends[1])
        treated = graph.product(key + '_treated', label, MaterialKind.MOLECULAR, state=scene)
        inputs = [(current, InputRole.TEMPLATE), (enzyme, InputRole.CATALYST)]
        if key == 'kinase':
            atp = graph.input('kinase_atp', 'ATP phosphate donor; amount unreported',
                              MaterialKind.MOLECULAR,
                              source='GEO GSM2459873, Extraction protocol, names free ATP removed after PNK')
            inputs.append((atp, InputRole.STRUCTURAL))
        graph.react(key, label, kind, inputs, (treated,))
        current = graph.product(key + '_recovered', 'RNA recovered by phenol extraction',
                                MaterialKind.MOLECULAR, state=scene)
        waste = graph.product(key + '_extract_waste', 'Separated extraction fractions',
                              MaterialKind.WASTE)
        graph.react(key + '_extract', 'Recover RNA by phenol extraction', StepKind.CLEANUP,
                    ((treated, InputRole.TEMPLATE), (phenol, InputRole.SELECTION)), (current, waste))
        graph.discard(waste, 'Separated extraction fractions; recovery remains unquantified.')
    gel = graph.input('initial_urea_page', '10% urea PAGE', MaterialKind.SELECTION)
    band = graph.product('initial_rna_band', 'Excised 25–160 nt end-treated RNA band',
                         MaterialKind.MOLECULAR, state=current.state)
    excluded = graph.product('initial_gel_reject', 'Material outside the retained gel fraction',
                             MaterialKind.WASTE)
    graph.react('size_select_rna', 'Excise the 25–160 nt RNA fraction', StepKind.SELECTION,
                ((current, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (band, excluded))
    graph.discard(excluded, 'Material outside the retained interval, including separated free ATP.')
    selected = graph.product('size_selected_rna', 'Recovered end-treated RNA for 3′ adapter ligation',
                             MaterialKind.MOLECULAR, state=band.state)
    residue = graph.product('initial_gel_residue', 'Spent gel from the recovered band',
                            MaterialKind.WASTE)
    graph.react('recover_initial_rna', 'Recover RNA from the excised band', StepKind.CLEANUP,
                ((band, InputRole.TEMPLATE),), (selected, residue))
    graph.discard(residue, 'Excluded after gel recovery; residual RNA remains unquantified.')
    return selected


def protocol_graph():
    graph = ProtocolGraph("fCLIP-seq HEK293T RNA-to-cDNA handoff",
                          authority=SOURCE, representation="published_instance")
    transcript = Segment("Selected RNA fragment", "X" * 32, placeholder=True,
                         note="Schematic width; native fragment sequence and length vary")
    input_rna = prepare_library_rna(graph, transcript)
    random3 = Segment("3′ adapter four random bases","NNNN",placeholder=True,
                      feature=feature('fclip.random3', 'umi', 'random',
                                      note='Methods: PCR duplicates collapsed on the 5′ and 3′ 4-nt random sequences.'))
    fixed3 = Segment("Published 3′ adapter body",TRUSEQ_SMALL_RNA_RA3)
    terminal_c = Segment('Blocked terminal dideoxy-C', 'C', note='Table S5 /3ddC/; no 3′ hydroxyl')
    adapter3_parts = [random3, fixed3, terminal_c]
    random5 = Segment("5′ adapter four random bases","NNNN",placeholder=True,
                      feature=feature('fclip.random5', 'umi', 'random',
                                      note='Methods: PCR duplicates collapsed on the 5′ and 3′ 4-nt random sequences.'))
    fixed5 = Segment("Published RNA 5′ adapter body",TRUSEQ_SMALL_RNA_RA5.replace("T","U"))
    donor3 = Scene()
    donor3.strand("3′ adapter", adapter3_parts, mod5="rApp", mod3="ddC")
    donor3.ligation_end("3′ adapter", random3.name, kind="single-strand",
                        polarity="5-prime", owner="adapter")
    adapter3 = graph.input("three_prime_adapter", "Table S5 3′ adapter",
                           MaterialKind.ADAPTER,state=donor3)
    ligase3 = graph.input("truncated_kq", "NEB T4 RNA ligase 2 truncated KQ",
                          MaterialKind.CATALYST)
    input_rna.state.ligation_end("RNA", transcript.name, kind="single-strand",
                                polarity="3-prime", owner="substrate")
    mixture = Scene()
    mixture.strand("ligated RNA", [transcript, *adapter3_parts], mod5="p", mod3="ddC")
    mixture.junction("ligated RNA", transcript.name, random3.name, "3′ adapter ligation")
    mixture.strand("free adapter", adapter3_parts, mod5="rApp", mod3="ddC")
    ligated = graph.product("three_prime_mix", "3′ adapter ligation products",
                            MaterialKind.MOLECULAR, state=mixture)
    graph.react("attach_three_prime", "INFERRED — donor and acceptor ends for reported 3′ adapter ligation",
                StepKind.LIGATION,
                ((input_rna, InputRole.TEMPLATE), (adapter3, InputRole.STRUCTURAL),
                 (ligase3, InputRole.CATALYST)), (ligated,),
                geometry=AdapterLigationGeometry.known(
                    "single-strand", adapter3.state, input_rna.state, statement="NEB M0373 identifies 5′ preadenylated "
                    "donor and RNA 3′ hydroxyl requirements. Table S5 gives the donor order. The "
                    "heterogeneity of the input RNA remain open."))
    gel = graph.input("urea_page", "10% denaturing urea-PAGE", MaterialKind.SELECTION)
    recovered_view = molecule("First ligation product", (transcript, *adapter3_parts),
                              junctions=((transcript.name,random3.name,"3′ adapter ligation"),))
    recovered_view.strands["molecule"].mod5 = "p"
    recovered_view.strands["molecule"].mod3 = "ddC"
    recovered = graph.product("three_prime_eluate", "Recovered 3′-adapter-bearing RNA",
                              MaterialKind.MOLECULAR,state=recovered_view)
    other = graph.product("nonselected_gel", "Separated nonselected gel fractions", MaterialKind.WASTE)
    band = graph.product("three_prime_band", "Excised first-ligation RNA band",
                         MaterialKind.MOLECULAR, state=recovered_view)
    graph.react("select_three_prime", "Excise the 3′-ligated RNA band from the denaturing gel",
                StepKind.SELECTION, ((ligated, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (band, other))
    residue = graph.product("three_prime_gel_residue", "Excluded gel material after RNA recovery",
                            MaterialKind.WASTE)
    graph.react("recover_three_prime", "Recover the 3′-ligated RNA from the excised gel", StepKind.CLEANUP,
                ((band, InputRole.TEMPLATE),), (recovered, residue))
    graph.discard(residue, "Gel material outside the recovered RNA fraction.")
    graph.discard(other, "Outside the excised fraction; free-adapter carryover is unquantified.")

    donor5 = molecule("Table S5 RNA 5′ adapter", (fixed5,random5))
    adapter = graph.input("five_prime_adapter", "Table S5 5′ adapter", MaterialKind.ADAPTER,state=donor5)
    ligase = graph.input("ligase", "T4 RNA ligase 1", MaterialKind.CATALYST)
    ends = Scene()
    retained_strand = recovered.state.strands["molecule"]
    substrate_end = retained_strand.segs[0]
    adapter_end = random5
    ends.strand("substrate", retained_strand.segs, label="3′-adapter-bearing RNA",
                mod5=retained_strand.mod5, mod3=retained_strand.mod3)
    ends.junction("substrate", transcript.name, random3.name, "Retained 3′ adapter ligation")
    ends.strand("adapter", [fixed5,adapter_end], label="Incoming Table S5 5′ adapter",mod3="OH")
    ends.ligation_end("substrate", substrate_end.name, kind="single-strand", polarity="5-prime", owner="substrate")
    ends.ligation_end("adapter", adapter_end.name, kind="single-strand", polarity="3-prime", owner="adapter")
    geometry = AdapterLigationGeometry.known(
        "single-strand", ends, statement="The selected RNA retains its Table S5 3′ adapter. The free 3′ end "
                  "of the Table S5 5′ adapter is the ligation acceptor for the selected RNA 5′ phosphate.")
    donor_parts = adapter.state.strands["molecule"].segs
    adapted = Construct([*donor_parts, *retained_strand.segs], name="Selected adapted RNA")
    adapted_view = molecule("Second ligation product",tuple(adapted),junctions=(
        (random5.name,transcript.name,"5′ adapter ligation"),
        (transcript.name,random3.name,"3′ adapter ligation"),
    ))
    adapted_view.strands["molecule"].mod3 = "ddC"
    tagged = graph.product("dual_adapter_rna", "RNA reported with both adapters attached",
                           MaterialKind.MOLECULAR,state=adapted_view)
    graph.react("attach_five_prime", "Attach the 5′ adapter to the recovered RNA", StepKind.LIGATION,
                ((recovered, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
                (tagged,), geometry=geometry)

    rtp = Construct([Segment("Table S5 RT primer","G"+revcomp(TRUSEQ_SMALL_RNA_RA3))])
    primer = graph.input("rt_primer", "Table S5 RT primer", MaterialKind.OLIGO,state=rtp)
    rt = graph.input("reverse_transcriptase", "SuperScript III", MaterialKind.CATALYST)
    retained_rna = tagged.state.strands["molecule"]
    rt_template = Construct(retained_rna.segs, name="Selected recovered dual-adapter RNA")
    rt_copy = PrimerExtension(rt_template, primer.state, len(rtp),
                              template_mod3=retained_rna.mod3,
                              statement="The entire Table S5 RT primer pairs to the retained 3′ adapter. "
                                        "The primer's 5′ G pairs with the terminal dideoxy-C.")
    first_strand = rt_copy.product("INFERRED — selected fully copied first strand")
    cdna_view = Scene()
    cdna_view.strand("original RNA", retained_rna.segs, label="Original adapted RNA", mod3=retained_rna.mod3)
    cdna_view.anneal("cDNA", list(first_strand), to="original RNA",
                     pair=(first_strand.segments[0].name, fixed3.name), label=first_strand.name)
    cdna_view.note("cDNA", "Representative extended RNA:cDNA hybrid before amplification. "
                   "Actual copy completion and residual RNA fates remain open.")
    cdna = graph.product("cdna", "First-strand cDNA from the doubly adapted RNA", MaterialKind.MOLECULAR,
                         state=cdna_view,inferred=True)
    graph.react("reverse_transcribe", "Reverse-transcribe the RNA after both adapter attachments",
                StepKind.REVERSE_TRANSCRIPTION,
                ((tagged, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
                (cdna,))
    rp1_contact = TRUSEQ_SMALL_RNA_RA5[:-5]
    rp1 = Construct([Segment("Table S5 5′ PCR primer",P5+rp1_contact)])
    rpix = Construct([
        Segment("P7",P7),
        Segment("source six-base sample index","NNNNNN",placeholder=True,
                feature=feature("fclip.sample_index","sample_index","whitelist",
                                whitelist="Published Table S5 TGGTCA and AAGCTA")),
        Segment("common 3′ PCR arm",TRUSEQ_SMALL_RNA_PCR_ARM),
    ],name="Table S5 indexed 3′ PCR primer family")
    forward = graph.input("pcr_forward", "Table S5 5′ PCR primer", MaterialKind.OLIGO,state=rp1)
    reverse = graph.input("pcr_reverse", rpix.name, MaterialKind.OLIGO,state=rpix)
    first_pcr = PrimerExtension(first_strand,rp1,len(rp1_contact),
                                statement="The 5′ PCR primer pairs to the copied RA5 interval.")
    founder = first_pcr.product("Selected first PCR copy")
    reverse_pcr = PrimerExtension(founder,rpix,len(fixed3.top),
                                  statement="A complete first PCR copy creates the indexed-primer site. "
                                            "The 21-base 3′ contact stops before the ddC-derived base. "
                                            "The adjoining base of the PCR primer differs from the RT primer.")
    phusion = graph.input("phusion", "Phusion HF polymerase", MaterialKind.CATALYST)
    indexed_copy = reverse_pcr.product("Selected indexed descendant")
    duplex = Scene.duplex(
        tuple(indexed_copy), label="INFERRED — representative indexed library duplex",
        unpaired=tuple(part.name + "'" for part in indexed_copy if part.is_role_token()),
    )
    legacy_read_primer = Construct([
        Segment("Illumina legacy Small RNA sequencing primer", "CGACAG" + TRUSEQ_SMALL_RNA_RA5,
                inferred=True),
    ])
    footprint = PrimerExtension(
        indexed_copy, legacy_read_primer, len(TRUSEQ_SMALL_RNA_RA5),
        "The 3′ portion of the vendor primer pairs with the copied 5′ RNA adapter if it is retained "
        "in the indexed descendant. The legacy primer's upstream segment and the study read remain unassigned.",
    )
    pcr_mixture = deepcopy(duplex)
    pcr_mixture.strand("Possible first PCR daughter", founder.segments,
                       label="INFERRED — 5′ primer-founded copy carrying the indexed-primer site")
    retained_parent = cdna.state.strands["cDNA"]
    pcr_mixture.strand("Possible unamplified cDNA", retained_parent.segs,
                       mod5=retained_parent.mod5, mod3=retained_parent.mod3,
                       label="Possible original first strand, separate from the indexed daughter")
    pcr_mixture.strand("Possible reaction companions", [
        role("Residual original RNA and other reaction components"),
    ], label="Recovery before gel selection is unresolved")
    amplified = graph.product("amplified_cdna", "Amplified cDNA and co-present reaction material",
                              MaterialKind.MOLECULAR, state=pcr_mixture, inferred=True)
    graph.react("amplify_library", "Amplify the first-strand preparation with Phusion HF", StepKind.PCR,
                ((cdna, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (phusion, InputRole.CATALYST)), (amplified,),
                geometry=StrandPCRGeometry(
                    cdna.state, (PCRStrandContact("cDNA", forward.id, rp1, len(rp1_contact)),),
                    "The Table S5 forward primer matches the retained first strand’s copied RA5 "
                    "interval. The indexed site is on a conditional daughter. Study occupancy "
                    "and the full published procedural record remain open.",
                ))
    graph.annotate(DetailView("amplify_library", "INFERRED — legacy Small RNA sequencing contact",
                              footprint.statement, state=footprint.rows()))
    for target, title, geometry in (
        ("reverse_transcribe","RT contact on the 3′ adapter",rt_copy),
        ("amplify_library","Indexed primer contact created after copying",reverse_pcr),
    ):
        graph.annotate(DetailView(target,"INFERRED — "+title,geometry.statement,
                                  state=geometry.rows()))
    library_gel = graph.input("library_gel", "6% acrylamide gel", MaterialKind.SELECTION)
    band = graph.product("selected_library_band", "Selected acrylamide band containing amplified cDNA",
                         MaterialKind.MOLECULAR, state=duplex, inferred=True)
    excluded = graph.product("nonselected_library_gel", "Separated library gel fractions", MaterialKind.WASTE)
    graph.react("select_library_band", "Select the amplified cDNA fraction on acrylamide", StepKind.SELECTION,
                ((amplified, InputRole.TEMPLATE), (library_gel, InputRole.SELECTION)), (band, excluded))
    graph.discard(excluded, "Outside the selected library band.")
    recovery = graph.input("library_gel_recovery", "Acrylamide library recovery conditions",
                           MaterialKind.CONDITION)
    library = graph.product("library_eluate", "Gel-purified cDNA library", MaterialKind.LIBRARY,
                            state=band.state, inferred=True)
    residue = graph.product("library_gel_residue", "Spent gel and unrecovered library fraction",
                            MaterialKind.WASTE)
    graph.react("recover_library", "Recover amplified cDNA from the selected gel band", StepKind.CLEANUP,
                ((band, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)), (library, residue))
    graph.discard(residue, "Outside the recovered sequencing library.")
    trim5 = "TACAGTCCGACGATC"
    if not TRUSEQ_SMALL_RNA_RA5.endswith(trim5):
        raise ValueError("The declared 5′ trim motif must match the published adapter interval")
    trim_view = Scene()
    trim_view.strand("Read 1 Cutadapt match", [
        Segment("Listed suffix of the RNA 5′ adapter", trim5),
    ])
    trim_view.strand("Read 2 Cutadapt match", [
        Segment("Listed RNA 3′ adapter body", TRUSEQ_SMALL_RNA_RA3),
    ])
    graph.annotate(DetailView("library_eluate", "Computational trimming motifs",
                              "GSM2459873 assigns a 5′-adapter motif to Read 1 and a 3′-adapter motif "
                              "to Read 2 before paired-read merging. The motifs are shown separately "
                              "from the physical library to leave actual read starts open.",
                              state=trim_view))
    acquisition = "Author sample GSM2459873 and SRA run SRR5179103"
    sequencer = graph.input("hiseq_2500", "HiSeq 2500 paired-read acquisition context",
                            MaterialKind.CONDITION, source=acquisition)
    submitted = graph.product("library_submitted", "Recovered fCLIP library at sequencing",
                              MaterialKind.LIBRARY, state=library.state)
    graph.react("submit_library", "Submit the recovered library for sequencing", StepKind.GENERIC,
                ((library, InputRole.TEMPLATE),(sequencer, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=acquisition)
    graph.declare_reviewed_scope((sequencer.id, "submit_library", submitted.id), acquisition)
    retained_reference = Construct(submitted.state.strands["top"].segs,
                                   name="Selected fully copied fCLIP library descendant")
    graph.sequence(submitted, SequencingPlan(
        library=retained_reference,
        acquired_roles=("Read 1", "Read 2"),
        deposited_reads=(DepositedReadLayout(
            "SRR5179103", (("Read 1", 151), ("Read 2", 151)),
            "https://www.ncbi.nlm.nih.gov/sra/SRR5179103",
        ),),
        read_uses={
            "Read 1": "Remove the listed 5′-adapter motif before merging.",
            "Read 2": "Remove the listed 3′-adapter motif before merging.",
        },
        limitation="For the HiSeq 2500 preparation GSM2459873, the GEO processing entry reports Cutadapt "
                   "trimming, PEAR merging and STAR "
                   "alignment to hg38 before cleavage-site analysis. Physical library ends, "
                   "acquisition mask and sequencing-primer placement remain open. The drawn "
                   "duplex follows the selected fully copied descendant.",
    ))
    graph.declare_reviewed_scope(
        ("size_selected_rna", "three_prime_adapter", "truncated_kq", "attach_three_prime",
         "three_prime_mix", "urea_page", "select_three_prime", "recover_three_prime", "five_prime_adapter", "ligase", "attach_five_prime",
         "rt_primer", "reverse_transcriptase", "reverse_transcribe", "pcr_forward", "pcr_reverse", "phusion",
         "amplify_library", "library_gel", "select_library_band", "library_gel_recovery",
         "recover_library", "library_eluate"),
        SOURCE,
    )
    graph.declare_reviewed_scope(
        ("purified_ip_rna", "dnase_enzyme", "dnase", "phenol_workup", "dnase_extract",
         "phosphatase_enzyme", "phosphatase", "phosphatase_extract", "kinase_enzyme", "kinase_atp", "kinase",
         "kinase_extract", "initial_urea_page", "size_select_rna", "recover_initial_rna"),
        "Authors' HEK293T replicate 1 preparation, GEO GSM2459873, Extraction protocol",
    )
    graph.add_source_item(SourceItem("defining_methods", "Complete oligo and library layout",
                                     "Kim et al. 2017 STAR Methods (version of record PDF, recovered "
                                     "2026-12-20), 'DROSHA fCLIP-seq - Library Preparation and High-Throughput "
                                     "Sequencing' and 'Sequence processing and alignment', with Table S5. "
                                     "The Methods confirm the GSM2459873 order of steps and name Table S5 as "
                                     "the oligo list. Formaldehyde crosslinking, DROSHA IP and Proteinase K "
                                     "precede the modelled RNA input. Cutadapt -g TACAGTCCGACGATC and "
                                     "-A TGGAATTCTCGGGTGCCAAGG, PEAR -n 50 and collapse on the 5′ and 3′ "
                                     "4-nt random sequences are stated. The Methods give no read cycles, "
                                     "loaded primers or sample-to-index assignment, which remain open."))
    graph.cover_source_item(SourceCoverage("defining_methods", "modelled", "library_submitted"))
    return graph


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing["library_submitted"]
    archive = plan.deposited_reads[0]
    states = graph.materials
    route = Workflow(MolecularState('Recovered 25–160 nt RNA fraction',
                                    tuple(states['size_selected_rna'].state.rows())), track_graph=False)
    route.react('Attach the preadenylated 3′ adapter and recover the ligated RNA',
                states['three_prime_eluate'].state.rows(), name='Selected 3′-adapter-bearing RNA')
    route.react('Ligate the 5′ adapter to the recovered RNA', states['dual_adapter_rna'].state.rows(),
                name='RNA with both adapter junctions')
    route.react('Prime the copied strand on the 3′ adapter', states['cdna'].state.rows(),
                name='INFERRED — extended first-strand RNA:cDNA hybrid',
                note='The primer’s 5′ G pairs with the 3′ adapter’s terminal dideoxy-C.')
    founder = states['amplified_cdna'].state.strands['Possible first PCR daughter']
    founder_view = Scene()
    founder_view.strand('First PCR daughter', founder.segs, label=founder.label)
    route.react('Copy the first cDNA to expose the indexed-primer site',
                founder_view.rows(), name='INFERRED — 5′ primer-founded copy')
    route.react('Add the sample index by PCR and recover the selected library band',
                states['library_submitted'].state.rows(), name='Selected indexed duplex')
    return "\n".join([
        head("fCLIP-seq"),
        '<main class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true"><h1>fCLIP-seq</h1>',
        '<p><a href="01_fclip-seq.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>', info(SOURCE),
        info("HEK293T fCLIP-seq using the matched sample record. "
             "Table S5 supplies the ordered stocks. The inferred primer contacts and indexed duplex describe selected template copies."),
        '<h2>From the selected RNA to the paired-end library</h2>',
        workflow_panel(route),
        '<details><summary>RNA recovery, end treatment and complete library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library_submitted')),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        panel(states['library_submitted'].state.rows(),
              caption='INFERRED — selected indexed duplex with the retained RNA interval'),
        info('Merged reads map the ends of DROSHA-associated RNA. Each adapter carries a '
             'junction-proximal four-base random window; the Methods collapse PCR duplicates '
             'on the pair of windows.'),
        read_spec_table(
            (read_spec(role, f"{length} stored", plan.read_uses[role], "include")
             for role, length in archive.reads),
            "Stored lengths for HEK293T replicate 1, HiSeq 2500. The sample reports trimming "
            "and merging the mates. Exact programmed cycles and native primer placement remain open.",
        ),
        f'<p><a href="{archive.source_url}">Matched archive run {archive.accession}</a></p>',
        '</section>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        f'<p><a href="{TABLE_S5}">Published Table S5</a></p>',
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("3′ ligation consumes the size-selected RNA",
          graph.steps["attach_three_prime"].inputs[0].material, "size_selected_rna")
    check("5′ ligation consumes the gel-recovered 3′ ligation product",
          graph.steps["attach_five_prime"].inputs[0].material, "three_prime_eluate")
    check("Reverse transcription consumes the dual-adapter RNA",
          graph.steps["reverse_transcribe"].inputs[0].material, "dual_adapter_rna")
    hybrid = graph.materials['cdna'].state
    original = hybrid.strands['original RNA']
    copied = hybrid.strands['cDNA']
    check('Terminal dideoxy-C is a physical base that pairs with the RT primer 5′ G',
          (original.segs[-1].top, original.mod3, copied.segs[0].top[0],
           original.span(original.segs[-1].name)[0] in copied.cells()), ('C', 'ddC', 'G', True))
    check("PCR uses the first-strand cDNA", graph.steps["amplify_library"].inputs[0].material, "cdna")
    check("Gel selection consumes the amplified library",
          graph.steps["select_library_band"].inputs[0].material, "amplified_cdna")
    check("Gel recovery consumes the selected band",
          graph.steps["recover_library"].inputs[0].material, "selected_library_band")
    check("Gel-purified library is the reported sequencing input",
          graph.terminals["library_submitted"].disposition, Disposition.SEQUENCING)
    check("Publishable page carries the graph-complete marker",
          'data-protocol-complete="true"' in render_page(), True)
    check.report()
