"""Private CHART roX2 capture and RNase H release model."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import (Construct, MolecularState, Row, Scene, Segment, Workflow, YAdapterVisual, panel,
                      revcomp, strand_row, workflow_from_protocol_graph, workflow_panel)
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from illumina import P5, P7, PE_PCR_PRIMER_2, PE_READ2_PRIMER, TRUSEQ_P5_FULL, TRUSEQ_READ1
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (AnnotationSlot, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceCoverage,
                            SourceDiscrepancy, SourceItem, StepKind, Terminal)
from protocol_model import role

SOURCE = "Simon et al. 2011, doi:10.1073/pnas.1113536108, Results and Materials and Methods"
SI = ("Simon et al. 2011, published PNAS SI Materials and Methods (Capture Oligonucleotides, "
      "Nucleic Acid Analysis, Sequence Analysis) and Table S2")
REPLICATE = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM833475"
ARCHIVE = "https://www.ncbi.nlm.nih.gov/sra/SRR364999"
R21_BODY = "TAACACCAATTTACCCTTTCGATG"
R21_CONTACT = Segment("R2.1b candidate DNA body", R21_BODY, inferred=True)
ROX2_CONTACT = Segment("roX2 RNA paired interval, NR_002105.3 positions 75–98",
                       revcomp(R21_BODY).replace("T", "U"),
                       inferred=True)
CONTACT_SOURCE = ("Published SI Table S2 R2.1 and SI Capture Oligonucleotides (RNase H C-oligos carry one "
                  "spacer and biotin-TEG); GEO GSM833475 R2.1b; RefSeq NR_002105.3 nt 75–98. Same body in the "
                  "biotinylated R2.1b inferred.")


def selected_chromatin(*, capture_state='unbound', dna_label='Associated genomic DNA interval'):
    """Render a representative roX2 interaction and the separate DNA carried with it."""
    scene = Scene()
    if capture_state == 'unbound':
        scene.strand('rox2', [role('roX2 RNA')], label='Chromatin-associated RNA')
    if capture_state in {'hybrid', 'on beads'}:
        scene.strand('rox2', [ROX2_CONTACT], label='INFERRED roX2 RNA contact')
        scene.anneal('capture', [R21_CONTACT], to='rox2',
                     pair=(R21_CONTACT.name, ROX2_CONTACT.name),
                     label='Bead-associated C-oligo' if capture_state == 'on beads' else 'C-oligo',
                     mod3='spacer–biotin-TEG')
    if capture_state == 'cleaved':
        scene.strand('capture', [R21_CONTACT], mod3='spacer–biotin-TEG',
                     label='C-oligo retained on resin after cleavage of hybridized RNA')
    top = Segment('Unassigned internal genomic sequence', 'N' * 18, placeholder=True)
    bottom = Segment('Complementary genomic strand', 'N' * 18, placeholder=True)
    scene.strand('genomic_top', [top], label=dna_label)
    scene.anneal('genomic_bottom', [bottom], to='genomic_top', pair=(bottom.name, top.name))
    return scene


PE_SOURCE = ("INFERRED standard Illumina Paired End adapter and PE PCR Primers 1.0/2.0 (Illumina adapter "
             "sequences, obsolete Paired End DNA oligos; 2026-12-20 standard-chemistry rule). Library route "
             "follows the cited Hi-C SOM (ref. S4): end repair, 3′ dA, PE adapter ligation, PE1.0/PE2.0 PCR.")
HIC_SOM = "Lieberman-Aiden et al. 2009, Science SOM, Shearing and size selection; Biotin pull-down and Paired End sequencing"
PE_TOP = TRUSEQ_READ1                                    # PE adapter top strand, 3′ T
PE_BOTTOM = revcomp(PE_READ2_PRIMER)[1:-4]                # phosphorylated PE adapter bottom strand


def chart_insert():
    return Segment('Sheared CHART DNA insert', 'N' * 24, placeholder=True)


class PELigatedFork:
    """INFERRED period Illumina PE adapter sealed to both dA ends of one fragment."""

    def __init__(self, insert):
        self.insert = Construct([insert])
        self.universal = PE_TOP
        self.other = 'A' + PE_BOTTOM
        self.stem = 13
        assert revcomp(self.universal[-self.stem:]) == self.other[:self.stem]

    @staticmethod
    def _title(name, sequence):
        return Segment(name, sequence, inferred=True).hover_text() + '; INFERRED standard Illumina PE'

    def rows(self):
        gutter = len(self.other) + 12
        tail = ' ' * gutter
        top = strand_row(self.insert, 'top', prefix=' ' * gutter + "5'- ", suffix=" -3'" + tail)
        bottom = strand_row(self.insert, 'bottom', prefix=' ' * gutter + "3'- ", suffix=" -5'" + tail)
        u = ('PE adapter Read 1 arm', self.universal, self._title('PE adapter top strand', self.universal))
        o = ('PE adapter Read 2 arm', self.other, self._title('dA + PE adapter bottom strand', self.other))
        top.visual = (top.visual,
                      YAdapterVisual(top.visual.start, 'left', *u, *o, self.stem),
                      YAdapterVisual(top.visual.end, 'right', *o, *u, self.stem))
        return [Row(), Row(), top, bottom, Row(), Row()]


def pe_adapter():
    top = [Segment('PE adapter Read 1 arm', PE_TOP[:-13], 'r1', inferred=True),
           Segment('PE adapter top stem', PE_TOP[-13:-1], 'r1', inferred=True),
           Segment('PE adapter 3′ dT', 'T', 'r1', inferred=True)]
    bottom = [Segment('PE adapter bottom stem', PE_BOTTOM[:12], 'r2', inferred=True),
              Segment('PE adapter Read 2 arm', PE_BOTTOM[12:], 'r2', inferred=True)]
    sc = Scene()
    sc.strand('PE top', top, label='INFERRED — PE adapter top strand')
    sc.anneal('PE bottom', bottom, to='PE top', pair=('PE adapter bottom stem', 'PE adapter top stem'),
              label='INFERRED — PE adapter bottom strand', mod5='p', unpaired=('PE adapter Read 2 arm',))
    sc.ligation_end('PE top', 'PE adapter 3′ dT', kind='cohesive', polarity='3-prime', owner='adapter')
    return sc


def chart_library(insert):
    return Construct((
        Segment('PE1.0 P5 and Read 1 arm', TRUSEQ_P5_FULL, 'p5', inferred=True),
        insert,
        Segment('PE Read 2 arm complement', revcomp(PE_READ2_PRIMER), 'r2', inferred=True),
        Segment('P7 arm complement', revcomp(P7), 'p7', inferred=True),
    ), name='INFERRED — Illumina PE library carrying CHART DNA')


def cleanup(graph, key, x, label, condition, *, kind=MaterialKind.MOLECULAR, source=HIC_SOM, inferred=True):
    st = graph.input(key + '_condition', condition, MaterialKind.CONDITION, source=source, inferred=inferred)
    y = graph.product(key + '_kept', 'Recovered preparation; recovery unquantified', kind, state=x.state)
    w = graph.product(key + '_waste', 'Physically separated cleanup fractions', MaterialKind.WASTE)
    graph.react(key, label, StepKind.CLEANUP, ((x, InputRole.TEMPLATE), (st, InputRole.CONDITION)),
                (y, w), source=source)
    graph.discard(w, 'Physical cleanup fraction; no perfect partition implied.')
    graph.declare_reviewed_scope((st.id, key), source)
    return y


def finish_library(graph, sheared):
    """INFERRED standard Illumina PE library (ref. S4 route, GEO 'Illumina PE ChIP-seq')."""
    insert = chart_insert()
    blunt = Scene.duplex([insert], label='INFERRED — blunt CHART DNA fragment')
    tailed = dA_tailed_scene(EndPreparedDuplex(Construct([insert])),
                             label='INFERRED — CHART DNA fragment with opposite 3′ dA ends')
    x = sheared
    for key, label, kind, reagent in (
        ('end_repair', 'Blunt and phosphorylate the fragment ends', StepKind.END_REPAIR,
         'T4 DNA polymerase, T4 polynucleotide kinase and Klenow'),
        ('a_tail', 'Add a 3′ dA to each strand', StepKind.TAILING, 'Klenow exo-minus with dATP'),
    ):
        mix = graph.input(key + '_mix', reagent, MaterialKind.CATALYST, inferred=True, source=HIC_SOM)
        product = graph.product(key + '_product', label, MaterialKind.MOLECULAR,
                                state=blunt if key == 'end_repair' else tailed, inferred=True)
        graph.react(key, 'INFERRED — ' + label, kind, ((x, InputRole.TEMPLATE), (mix, InputRole.CATALYST)),
                    (product,), source=HIC_SOM)
        graph.declare_reviewed_scope((mix.id, key), HIC_SOM)
        x = cleanup(graph, key + '_cleanup', product, 'INFERRED — purify the DNA', 'Column cleanup')
    geometry = AdapterLigationGeometry.known(
        'cohesive', pe_adapter(), x.state,
        statement='INFERRED dA/dT contact between the dA-tailed CHART DNA and the standard Illumina '
                  'Paired End adapter. The phosphorylated bottom strand seals to the insert 3′ dA.')
    adapter = graph.input('pe_adapter', 'Illumina Paired End adapter (inferred standard)',
                          MaterialKind.ADAPTER, state=geometry.scenes[0], inferred=True, source=PE_SOURCE)
    ligase = graph.input('pe_ligase', 'T4 DNA ligase with ATP', MaterialKind.CATALYST, inferred=True,
                         source=HIC_SOM)
    ligated = graph.product('pe_ligated', 'Ligated fragments, free adapters and reaction companions',
                            MaterialKind.MOLECULAR, state=PELigatedFork(insert), inferred=True)
    graph.react('ligate_pe', 'INFERRED — ligate the PE adapter to both dA ends', StepKind.LIGATION,
                ((x, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
                (ligated,), geometry=geometry, source=PE_SOURCE)
    graph.declare_reviewed_scope((adapter.id, ligase.id, 'ligate_pe'), PE_SOURCE)
    x = cleanup(graph, 'adapter_cleanup', ligated, 'INFERRED — remove unligated adapters',
                'Wash or size selection removing free adapters')
    pe1 = graph.input('pe1', 'Illumina PE PCR Primer 1.0 (inferred standard)', MaterialKind.OLIGO,
                      state=Construct([Segment('PE1.0', TRUSEQ_P5_FULL, inferred=True)]), inferred=True,
                      source=PE_SOURCE)
    pe2 = graph.input('pe2', 'Illumina PE PCR Primer 2.0 (inferred standard)', MaterialKind.OLIGO,
                      state=Construct([Segment('PE2.0', PE_PCR_PRIMER_2, inferred=True)]), inferred=True,
                      source=PE_SOURCE)
    pol = graph.input('pe_polymerase', 'High-fidelity PCR polymerase', MaterialKind.CATALYST, inferred=True,
                      source=HIC_SOM)
    library_state = chart_library(insert)
    amplified = graph.product('pe_amplified', 'Amplified PE library, original DNA and free primers',
                              MaterialKind.MOLECULAR, state=library_state, inferred=True)
    graph.react('pe_pcr', 'INFERRED — amplify with PE1.0 and PE2.0', StepKind.PCR,
                ((x, InputRole.TEMPLATE), (pe1, InputRole.STRUCTURAL), (pe2, InputRole.STRUCTURAL),
                 (pol, InputRole.CATALYST)), (amplified,),
                geometry=PCRGeometry.exact(
                    library_state, PCRPrimer('PE1.0', TRUSEQ_P5_FULL, inferred=True),
                    PCRPrimer('PE2.0', PE_PCR_PRIMER_2, inferred=True),
                    statement='INFERRED standard PE primers on the completed library ends. On the forked '
                              'ligation product PE2.0 primes first; the PE1.0 site exists after that copy.'),
                source=PE_SOURCE)
    graph.declare_reviewed_scope((pe1.id, pe2.id, pol.id, 'pe_pcr'), PE_SOURCE)
    library = cleanup(graph, 'library_cleanup', amplified, 'INFERRED — purify the amplified library',
                      'Bead or column cleanup of the PCR product', kind=MaterialKind.LIBRARY)
    run_source = 'GEO GSM833475 / SRA SRR364999 (Illumina Genome Analyzer IIx, two 40-base mates); SI Sequence Analysis'
    instrument = graph.input('gaiix', 'Illumina Genome Analyzer IIx', MaterialKind.CONDITION, source=run_source)
    loaded = graph.product('sequencing_library', 'CHART PE library at Genome Analyzer IIx acquisition',
                           MaterialKind.LIBRARY, state=library_state)
    graph.react('load_gaiix', 'Load the purified library on the Genome Analyzer IIx', StepKind.GENERIC,
                ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)), (loaded,),
                changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((instrument.id, 'load_gaiix', loaded.id), run_source)
    from seqprimers import custom
    primers = (custom('Read 1', 'PE Read 1 Sequencing Primer', TRUSEQ_READ1, PE_SOURCE),
               custom('Read 2', 'PE Read 2 Sequencing Primer', PE_READ2_PRIMER, PE_SOURCE))
    graph.sequence(loaded, SequencingPlan(
        library=library_state, primers=primers, acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 40, 'Read 2': 40}, read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='SRR364999 stores two fixed 40-base mates on the Genome Analyzer IIx. The PE read '
                   'primers are inferred standard Illumina parts. GEO calls the preparation a modified '
                   'Illumina PE ChIP-seq protocol without stating the modification.'))


def protocol_graph():
    graph = ProtocolGraph("CHART-seq roX2 capture and RNase H elution",
                          authority=SOURCE)
    extract = graph.input("extract", "Reversibly crosslinked Drosophila chromatin extract",
                          MaterialKind.MOLECULAR, primary=True, state=selected_chromatin(), source=SOURCE)
    replicate = "GEO GSM833475, roX2 CHART RNase-eluted replicate 1, Treatment protocol"
    probes = graph.input("probes", "Biotinylated DNA C-oligos R2.1b–R2.3b targeting roX2",
                         MaterialKind.OLIGO, source=replicate)
    hybrid = graph.product("hybrid", "roX2–capture DNA hybrids in chromatin extract",
                           MaterialKind.MOLECULAR, state=selected_chromatin(capture_state='hybrid'))
    hybridization = graph.input("hybridization", "Overnight incubation at room temperature",
                                MaterialKind.CONDITION, source=replicate)
    graph.react("hybridize", "Hybridize the C-oligos to roX2 overnight",
                StepKind.HYBRIDIZATION,
                ((extract, InputRole.TEMPLATE), (probes, InputRole.STRUCTURAL),
                 (hybridization, InputRole.CONDITION)),
                (hybrid,), source=replicate)
    graph.declare_reviewed_scope((extract.id,), SOURCE)
    graph.declare_reviewed_scope((probes.id, hybridization.id, "hybridize"),
                                 replicate + "; " + CONTACT_SOURCE)
    graph.annotate(SourceDiscrepancy(
        "hybridize", "Preclearing in the RNase H-eluted route",
        (SourceClaim("Published Materials and Methods, RNase H elution",
                     "The RNase H preparation omits prebinding to UltraLink streptavidin resin."),
         SourceClaim("GEO GSM833475, Treatment protocol",
                     "The common opening description lists preclearing before describing the two elution variants.")),
        "Follow the published RNase H-specific instruction.",
        "The article gives an explicit exception for this elution route.",
        "The deposited sample does not independently resolve whether a preclear was performed."))


    beads = graph.input("streptavidin", "Invitrogen MyOne C1 streptavidin capture beads",
                        MaterialKind.SELECTION, source=SOURCE)
    captured = graph.product("captured", "Bead-associated C-oligo hybrids and chromatin",
                             MaterialKind.MOLECULAR,
                             state=selected_chromatin(capture_state='on beads'))
    unbound = graph.product("wash_fraction", "Separated unbound material and washes",
                            MaterialKind.WASTE)
    graph.react("capture", "Capture biotinylated C-oligos and wash the bound preparation",
                StepKind.AFFINITY_CAPTURE,
                ((hybrid, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (captured, unbound), source=SOURCE)
    graph.declare_reviewed_scope((beads.id, "capture"),
                                 "Published CHART Materials and Methods, CHART enrichment and RNase H elution")
    graph.discard(unbound, "Only the retained bead fraction proceeds to enzymatic elution.")

    rinse = graph.input("rnase_h_final_rinse", "Source RNase H rinse and resuspension buffer",
                        MaterialKind.CONDITION, source=SOURCE)
    rinsed = graph.product("rinsed_resin", "Capture resin after the final RNase H buffer rinse",
                           MaterialKind.MOLECULAR, state=captured.state)
    rinse_remainder = graph.product("rinse_remainder", "Physically separated final rinse",
                                    MaterialKind.WASTE)
    graph.react("final_rinse", "Rinse the retained resin in RNase H buffer before adding enzyme",
                StepKind.CLEANUP, ((captured, InputRole.TEMPLATE), (rinse, InputRole.CONDITION)),
                (rinsed, rinse_remainder), source=SOURCE)
    graph.discard(rinse_remainder, "The final rinse is separated before resuspension for RNase H.")
    enzyme = graph.input("rnase_h", "RNase H added after resuspension", MaterialKind.CATALYST)
    digested = graph.product("digested", "Resin and soluble mixture after RNA cleavage",
                             MaterialKind.MOLECULAR,
                             state=selected_chromatin(capture_state='cleaved',
                                                       dna_label='Released genomic DNA interval'))
    graph.react("digest_hybrid_rna", "Cleave hybridized RNA in the resuspended bead preparation",
                StepKind.DIGESTION,
                ((rinsed, InputRole.TEMPLATE), (rinse, InputRole.CONDITION),
                 (enzyme, InputRole.CATALYST)), (digested,), source=SOURCE,
                reason="The published RNase H variant uses a fresh aliquot of the same "
                       "buffer formulation after removing the final rinse.")
    graph.declare_reviewed_scope((rinse.id, "final_rinse", enzyme.id, "digest_hybrid_rna"),
                                 "Published CHART Materials and Methods, RNase H elution")

    eluate = graph.product("eluate", "Recovered CHART eluate containing associated chromatin DNA",
                           MaterialKind.MOLECULAR,
                           state=selected_chromatin(capture_state='none',
                                                     dna_label='Genomic DNA retained in the eluate'))
    resin = graph.product("remaining_resin", "Resin with retained C-oligos and other bound material",
                          MaterialKind.WASTE)
    separation = graph.input("separate_resin", "Resin and eluate separation",
                             MaterialKind.CONDITION, source=SOURCE)
    graph.react("recover_eluate", "Separate the RNase H eluate from the resin",
                StepKind.EXTRACTION,
                ((digested, InputRole.TEMPLATE), (separation, InputRole.CONDITION)), (eluate, resin),
                changes_molecule=False, source=SOURCE)
    graph.discard(resin, "The resin is separated from the sequenced preparation.")
    edta = graph.input("edta_stop", "EDTA for the RNase H stop", MaterialKind.CONDITION,
                       source=SOURCE)
    stopped = graph.product("stopped_eluate", "Recovered eluate after the RNase H stop",
                            MaterialKind.MOLECULAR, state=eluate.state)
    graph.react("stop_rnase_h", "Stop the RNase H reaction with EDTA after separating the beads",
                StepKind.QUENCHING, ((eluate, InputRole.TEMPLATE), (edta, InputRole.CONDITION)),
                (stopped,), source=SOURCE)
    graph.declare_reviewed_scope((separation.id, "recover_eluate", edta.id, "stop_rnase_h"),
                                 "Published CHART Materials and Methods, RNase H elution")
    xlr = graph.input("reverse_xlinks", "Proteinase K, SDS and Tris for deproteinization and cross-link reversal",
                      MaterialKind.CONDITION, source=SI)
    released = graph.product("decrosslinked", "Nucleic acids after cross-link reversal",
                             MaterialKind.MOLECULAR, state=eluate.state)
    graph.react("reverse_crosslinks", "Deproteinize the eluate and reverse cross-links",
                StepKind.THERMAL_TREATMENT,
                ((stopped, InputRole.TEMPLATE), (xlr, InputRole.CONDITION)), (released,), source=SI)
    graph.declare_reviewed_scope((xlr.id, "reverse_crosslinks"), SI + ", Nucleic Acid Analysis")
    reference = "Simon et al. 2013, Current Protocols, Basic Protocol 4, step 3a"
    extraction = graph.input("reference_extraction", "Reference phenol–chloroform–isoamyl alcohol partition",
                             MaterialKind.CONDITION, source=reference, inferred=True)
    recovered = graph.product("reference_aqueous", "Reference aqueous phase containing CHART nucleic acids",
                              MaterialKind.MOLECULAR, inferred=True, state=released.state)
    organic = graph.product("reference_organic", "Organic phase and interphase", MaterialKind.WASTE)
    graph.react("reference_partition", "INFERRED — isolate the DNA in the aqueous phase",
                StepKind.EXTRACTION,
                ((released, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)),
                (recovered, organic), changes_molecule=False, source=reference,
                reason="The SI states only that DNA fragments were isolated; the later CHART "
                       "methods article supplies the isolation used here as a reference.")
    graph.discard(organic, "The later procedural reference carries forward the aqueous phase.")
    graph.declare_reviewed_scope(("reference_extraction", "reference_partition"), reference)
    shear_source = SI + ", Sequence Analysis, citing ref. S4 (Lieberman-Aiden et al. 2009 SOM)"
    shear = graph.input("library_shear", "Further shearing of the isolated CHART DNA",
                        MaterialKind.CONDITION, source=shear_source)
    sheared = graph.product("library_input", "Further-sheared CHART DNA for library preparation",
                            MaterialKind.MOLECULAR,
                            state=selected_chromatin(capture_state='none',
                                                      dna_label='Local interval of a sheared DNA fragment'))
    graph.react("shear_dna", "Shear the isolated CHART DNA further",
                StepKind.FRAGMENTATION, ((recovered, InputRole.TEMPLATE), (shear, InputRole.CONDITION)),
                (sheared,), source=shear_source)
    graph.declare_reviewed_scope((shear.id, "shear_dna"), shear_source)
    finish_library(graph, sheared)
    graph.add_source_item(SourceItem(
        "supplement", "Original Supporting Information",
        "Published PNAS SI (user download 2026-12-22): Capture Oligonucleotides, Nucleic Acid Analysis, "
        "Sequence Analysis and Table S2 read. The SI gives the probe bodies and RNase H probe "
        "modification, cross-link reversal, and further shearing (ref. S4) before Illumina GAIIx/HiSeq "
        "sequencing. It describes no library oligos. The cited Hi-C SOM (ref. S4) and GEO GSM833475 "
        "identify an Illumina paired-end preparation; its standard PE adapter, PE1.0/PE2.0 PCR primers "
        "and read primers are drawn inferred under the 2026-12-20 standard-chemistry rule. The "
        "December 2011 Kingston Lab companion is cited by neither the article nor the SI and is not a "
        "procedural source for this route."))
    graph.cover_source_item(SourceCoverage("supplement", "modelled", "pe_pcr"))
    return graph


PAGE_FILE = "chart-seq.html"


def render_page():
    from page import head, info
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    terminal = 'sequencing_library'
    start = graph.materials['extract']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, action, caption in (
        ('hybrid', 'Hybridize the C-oligo to roX2',
         'The capture oligo pairs with roX2 RNA. Associated genomic DNA is a separate molecule. '
         'The R2.1 body is printed in SI Table S2; the RNase H probes carry one spacer and biotin-TEG.'),
        ('captured', 'Retain the hybrid on streptavidin beads',
         'The biotinylated C-oligo keeps the hybrid and associated chromatin in the bead fraction.'),
        ('eluate', 'Release and recover the associated chromatin',
         'RNase H cuts the RNA in the RNA–DNA hybrid. The released fraction carries genomic DNA away '
         'from resin bearing C-oligos.'),
        ('library_input', 'Recover and shear the genomic DNA',
         'Cross-links are reversed and the DNA is isolated and sheared further before library construction.'),
        ('a_tail_product', 'INFERRED — prepare the fragment ends',
         'End repair and a 3′ dA on each strand make the fragment ready for the PE adapter.'),
        ('pe_ligated', 'INFERRED — ligate the PE adapter to both ends',
         'The forked adapter pairs only in its stem; the two arms carry the Read 1 and Read 2 sites.'),
        ('pe_amplified', 'INFERRED — PCR completes the flow-cell ends',
         'PE1.0 and PE2.0 copy the adapter arms and add the P5 and P7 ends.'),
    ):
        state = graph.materials[key].state
        if isinstance(state, Construct):
            state = Scene.duplex(list(state), label=state.name)
        retained.react(action, state.rows(), name=action, note=caption)

    return assemble_page(graph, [
        head("CHART-seq"), '<main class="wrap" data-protocol-complete="true"><h1>CHART-seq</h1>',
        '<p>The RNase H-eluted roX2 preparation recovers genomic DNA from chromatin associated '
        'with roX2 RNA in Drosophila and reads it as a paired-end Illumina library. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1073/pnas.1113536108">Simon et al., PNAS (2011)</a> · '
        '<a href="01_chem.html">Research notes</a></p>',
        info('The capture, RNase H release, cross-link reversal and further shearing follow the '
             'article and its Supporting Information. The SI describes no library oligos. The '
             'library is drawn as the standard Illumina Paired End preparation of the cited Hi-C '
             'method, marked inferred. The replicate record calls it a modified PE ChIP-seq '
             'preparation without stating the change.'),
        AnnotationSlot.INTRO,
        '<h2>From captured chromatin to the paired-end library</h2>',
        workflow_panel(retained),
        SequencingReadout(
            terminal,
            caption='INFERRED — Illumina PE library with candidate Read 1 and Read 2 sites',
            reads=(SourceRead('Read 1', 40, 'One end of an enriched genomic DNA fragment', 'include'),
                   SourceRead('Read 2', 40, 'Opposite end of the same fragment', 'include'))),
        '<p>Uniquely mapped reads give enrichment relative to input. '
        f'<a href="{ARCHIVE}">SRR364999</a> stores the two fixed 40-base mates of replicate 1 '
        f'(<a href="{REPLICATE}">GSM833475</a>).</p>',
        '<details><summary>Full capture, release and library graph</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal)), '</details>',
        '<details><summary>Library PCR primer contacts</summary>',
        panel(graph.steps['pe_pcr'].geometry.rows(),
              caption='INFERRED — PE1.0 and PE2.0 on the completed library ends'),
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</main>',
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("The final rinse acts on the bead-retained preparation",
          graph.steps["final_rinse"].inputs[0].material, "captured")
    check("RNase H acts after the dedicated buffer rinse",
          graph.steps["digest_hybrid_rna"].inputs[0].material, "rinsed_resin")
    check("Enzymatic elution and physical separation remain distinct",
          graph.steps["recover_eluate"].inputs[0].material, "digested")
    hybrid = graph.materials["hybrid"].state.strands
    check("The roX2 candidate is paired to the local 24-base DNA window",
          (hybrid["capture"].partner, hybrid["capture"].segs[0].top, hybrid["rox2"].segs[0].top),
          ("rox2", R21_BODY, "CAUCGAAAGGGUAAAUUGGUGUUA"))
    check("Further shearing consumes the isolated DNA",
          graph.steps["shear_dna"].inputs[0].material, "reference_aqueous")
    check("Every authoritative source item is accounted for", graph.publication_problems(), [])
    check("Publishable page carries the graph-complete marker",
          'data-protocol-complete="true"' in render_page(), True)
    from checks import Source, have
    from storage import sources_root
    src = Source(sources_root() / Path(__file__).resolve().parents[1].name /
                 'user_chart_seq_pnas.1113536108_si.pdf.txt', 'Published SI Table S2')
    if have(check, src, label='Published SI'):
        text = ''.join(src.path.read_text().split())
        check('SI Table S2 prints the R2.1 body (5′→3′)', 'TAACACCAATTTACCCTTTCGATG' in text, True)
        check('SI states the RNase H C-oligo modification',
              'singleoligoethyleneglycolspacerandbiotin-TEG' in text, True)
    check.report()


if __name__ == "__main__":
    selftest()
