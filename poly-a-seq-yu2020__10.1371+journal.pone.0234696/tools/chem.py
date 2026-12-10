"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Scene, Segment, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import DepositedReadLayout, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, AnnotationSlot, DetailView, SourceItem, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from seqprimers import read_spec, read_spec_table

PAGE_FILE = 'poly-a-seq.html'
TITLE = 'Poly(A)-seq — Yu et al. 2020'
TAIL_WINDOW = 'A' * 10
ACQUISITIONS = {
    'nextseq': ('NextSeq 500', {'Read 1': 300}),
    'hiseq': ('HiSeq X Ten', {'Read 1': 150, 'Read 2': 150}),
    'novaseq': ('NovaSeq 6000', {'Read 1': 250, 'Read 2': 250}),
}
DEPOSITED = {
    'nextseq': DepositedReadLayout(
        'SRR5314571', (('Read 1', 301),), 'https://www.ebi.ac.uk/ena/browser/api/xml/SRR5314571',
    ),
    'hiseq': DepositedReadLayout(
        'SRR10058828', (('Read 1', 150), ('Read 2', 150)),
        'https://www.ebi.ac.uk/ena/browser/api/xml/SRR10058828',
    ),
}

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled', product=None, structural=(), geometry=None, state=None, reason=None):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION, S.LIGATION, S.DEPHOSPHORYLATION, S.PHOSPHORYLATION}
    stock = g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, R.CATALYST if catalyst else R.CONDITION)]
    inputs.extend((a, R.STRUCTURAL) for a in structural)
    kwargs = {}
    if kind == S.MAGIC:
        kwargs['reason'] = reason or 'Source operation established; exact molecular transition/kit internals unassembled. No accepted absence claim.'
    if kind == S.REVERSE_TRANSCRIPTION and not structural:
        inputs.append((g.input(key + '_primer', 'Source RT primer; geometry unassembled', K.OLIGO, state=scene(key + '_primer', '[source RT primer]')), R.STRUCTURAL))
    if kind == S.LIGATION:
        if geometry is None or not structural:
            raise ValueError(f"{key} requires explicit ligation geometry and an adapter stock")
        kwargs['geometry'] = geometry
    y = g.product(key + '_product', product or label + '; physical companions retained until separation', K.MOLECULAR, state=state)
    g.react(key, label, kind, inputs, (y,), **kwargs); return y

def clean(g, key, x, label, *, recovered_state=None):
    condition = g.input(key + '_condition', label, K.CONDITION)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified',
                     K.MOLECULAR, state=recovered_state)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste))
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept

def qc(g, key, x, measurement, condition):
    kept = g.product(key + '_kept', 'Retained preparation', K.MOLECULAR, state=x.state)
    aliquot = g.product(key + '_aliquot', 'Separate analytical aliquot', K.QC, state=x.state)
    g.react(key, 'Allocate an aliquot for ' + measurement, S.SPLIT,
            ((x, R.TEMPLATE),), (kept, aliquot))
    assay = g.input(key + '_assay', condition, K.CONDITION)
    measured = g.product(key + '_measured', 'Analyzed material from ' + measurement,
                         K.QC, state=aliquot.state)
    result = g.product(key + '_result', 'Recorded ' + measurement, K.QC)
    g.react(key + '_measure', 'Measure ' + measurement, S.GENERIC,
            ((aliquot, R.TEMPLATE), (assay, R.CONDITION)), (measured, result),
            changes_molecule=False)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Material allocated to the source measurement.'))
    g.mark_terminal(Terminal(result.id, Disposition.QC, 'Recorded result separate from the analyzed material.'))
    g.declare_reviewed_scope((key, key + '_assay', key + '_measure'),
                             'Published PMC7297374 Materials and Methods, lines 77–79')
    return kept

SOURCE='PublishedPMC7297374 Methods77–99/Results126–130,299;S1/S2workbookheadersonly. NextSeqScriptSeq andHiSeq/NovaSMARTer actualpreparationskeptseparate.'
SCRIPTSEQ_SOURCE = "Epicentre ScriptSeq v2, EPILIT329 Rev. C (8/2014), Fig. 1 and §§3.C–E"
def native_tail_parts():
    return [role('representative retained 3′ mRNA fragment'),
            role('remaining poly(A) tract; length unassigned'),
            Segment('Representative terminal poly(A) window', TAIL_WINDOW, inferred=True)]


DYNABEADS_61005_SOURCE = (
    "Yu et al., HeLa spike-in Methods, and Invitrogen Dynabeads Oligo(dT)25, "
    "catalogue 61005, vendor protocol."
)


def capture_tracts(*, named_stock):
    window = Segment('Bead oligo(dT) contact window', 'T' * len(TAIL_WINDOW))
    remainder = (Segment('Rest of the catalogue dT25 tract', 'T' * (25 - len(TAIL_WINDOW)))
                 if named_stock else role('Rest of bead oligo(dT); length unassigned'))
    return [remainder, window]


def capture_view(*, named_stock):
    view = rnase_end_scene()
    tail = native_tail_parts()[-1]
    remainder, window = capture_tracts(named_stock=named_stock)
    view.anneal('bead oligo', [remainder, window], to='native RNA',
                pair=(window.name, tail.name), unpaired=(remainder.name,),
                label='Bead-associated oligo(dT), selected local contact')
    return view


def rnase_end_scene():
    sc = Scene()
    sc.strand('native RNA', native_tail_parts(), mod5='OH', mod3='OH',
              label='native 3′ end of a fragment cleaved upstream')
    sc.strand('cleaved RNA', [role('possible carried fragment with a newly cleaved end')],
              label='independent RNase T1 cleavage-end class', mod3='phosphate')
    return sc


def native_end_ligation_view(substrate, stock, *, ligated=False):
    sc = Scene()
    native = substrate.strands['native RNA']
    cleaved = substrate.strands['cleaved RNA']
    donor = stock.strands['adapter']
    native_parts = [*native.segs, *donor.segs] if ligated else native.segs
    sc.strand('native RNA', native_parts, mod5=native.mod5,
              mod3=donor.mod3 if ligated else native.mod3,
              label='local ligated RNA' if ligated else 'local retained native 3′ RNA end')
    sc.strand('cleaved RNA', cleaved.segs, mod3=cleaved.mod3, label=cleaved.label)
    if ligated:
        sc.junction('native RNA', native.segs[-1].name, donor.segs[0].name,
                    'sealed native-end junction')
    else:
        sc.strand('adapter', donor.segs, label=donor.label, mod5=donor.mod5, mod3=donor.mod3)
        sc.ligation_end('adapter', donor.segs[0].name, kind='single-strand',
                        polarity='5-prime', owner='adapter',
                        text='adapter 5′ donor; exact chemistry unassigned')
        sc.ligation_end('native RNA', native.segs[-1].name, kind='single-strand',
                        polarity='3-prime', owner='substrate', text='native RNA 3′ hydroxyl')
    return sc


def rt_contact_scene(ligated):
    sc = deepcopy(ligated)
    adapter_end = sc.strands['native RNA'].segs[-1]
    primer = Segment('RT primer contact window', 'xxxxx', placeholder=True)
    sc.anneal('DNA RT primer', [primer], to='native RNA',
              pair=(primer.name, adapter_end.name), mod3='OH',
              label='Adapter-complementary contact; window length symbolic')
    return sc


def first_cdna_scene(*, retained_rna=None, digested=False):
    sc = Scene() if digested else deepcopy(retained_rna)
    sc.strand('first cDNA', [role('incorporated RT primer; adapter-complementary'),
                            Segment('Copied terminal poly(A) window', revcomp(TAIL_WINDOW), inferred=True),
                            role('remaining copied poly(T) tract; length unassigned'),
                            role('cDNA copied upstream of the tail')],
              label='representative first cDNA shown independently')
    if digested:
        sc.strand('RNA companions', [role('Digested RNA and reaction companions')])
    return sc


def tagged_first_cdna_scene(retained):
    first_strand = retained.strands["first cDNA"]
    sc = Scene()
    sc.strand("tagged cDNA", [*first_strand.segs,
                              role("ScriptSeq terminal tag copied onto the cDNA 3′ end")],
              label="representative terminal-tagged first-strand cDNA")
    return sc


def allocate_library_rna(graph, stock, label):
    selected = graph.product('selected_rna_input', label, K.MOLECULAR, state=stock.state)
    rest = graph.product('rna_input_remainder', 'Any untransferred RNA from the source preparation',
                         K.MOLECULAR)
    graph.react('allocate_library_rna', 'Select the study RNA input for library preparation',
                S.SPLIT, ((stock, R.TEMPLATE),), (selected, rest),
                changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                                 'Remaining stock and its use are unassigned.'))
    graph.declare_reviewed_scope(('allocate_library_rna',), SOURCE)
    return selected


def protocol_graph_for(mode='nextseq'):
    if mode not in {'nextseq','hiseq','novaseq'}:raise ValueError('Explicit sourcepreparation/readout route required')
    g=ProtocolGraph('Poly(A)-seq Yu2020 '+mode+' — privatepartialpath',authority=SOURCE,representation='published_instance')
    rna_source = ('Source total RNA after TRIzol isolation and RQ1 DNase treatment'
                  if mode == 'nextseq' else 'Prepared total RNA from HeLa cells')
    x = g.input('total_rna', rna_source, K.MOLECULAR, primary=True)
    if mode == 'nextseq':
        x = qc(g, 'purity', x, 'RNA purity and quantity', 'Bio-Rad SmartSpec Plus absorbance at 260 and 280 nm')
        x = qc(g, 'integrity', x, 'RNA integrity', '1.5% agarose gel electrophoresis')
    else:
        x = allocate_library_rna(g, x, '5 µg total HeLa RNA selected before fragmentation')
    x=op(g,'rnase',x,'SourceRNaseT1fragmentation37C3minNextSeq;laterrouteconditionsnotassigned',S.DIGESTION,reagent='SourceRNaseT1',product='NativepolyA3prime-end-containingfragments andotherRNAfragmentswithnewendclasses; no biologicalRNAdepletionyet',state=rnase_end_scene())
    if mode == 'nextseq':
        x = allocate_library_rna(g, x, '5.1 µg fragmented total RNA selected before capture')
    named_beads = mode != 'nextseq'
    bead_view = Scene()
    bead_view.strand('bead oligo', capture_tracts(named_stock=named_beads),
                     label='Oligo(dT) on the magnetic bead')
    capture_source = DYNABEADS_61005_SOURCE if named_beads else SOURCE
    beads = g.input('polya_beads',
                    'Invitrogen Dynabeads Oligo(dT)25 (61005)' if named_beads
                    else 'Invitrogen oligo(dT)-conjugated magnetic beads',
                    K.SELECTION, state=bead_view, source=capture_source)
    bound = g.product('poly_kept', 'Recovered poly(A)-associated RNA preparation',
                      K.MOLECULAR, state=capture_view(named_stock=named_beads))
    waste = g.product('poly_removed', 'Physical fraction outside the captured preparation', K.WASTE)
    g.react('capture', 'Capture polyadenylated fragments through oligo(dT) hybridization',
            S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (beads, R.SELECTION)), (bound, waste),
            source=capture_source)
    g.discard(waste, 'Outside the retained RNA fraction.')
    x = bound
    if mode!='nextseq':
        control=g.input('spike_rna','Independentlysynthesized40A/120AspikeRNAs;source30pgor9pgsamplechoiceunassigned;upstreamPCR/BsrDI/T7/PAGEunassembled',K.MOLECULAR,primary=True)
        y=g.product('spiked','PhysicalpolyAselectedRNAplusspikeRNAs',K.MOLECULAR,state=x.state);g.react('spike','SourcespikeadditionAFTERoligo-dTcapture',S.POOL,((x,R.TEMPLATE),(control,R.TEMPLATE)),(y,));x=y
    adapter_stock = Scene()
    adapter_stock.strand('adapter', [Segment('GnomeGen adapter contact window', 'XXXXX', placeholder=True)],
                         label='GnomeGen 3′ adapter; sequence and activation chemistry unassigned')
    adapter=g.input('three_ligation_adapter','Source GnomeGen 3′ adapter',K.ADAPTER,
                    state=adapter_stock)
    ready = native_end_ligation_view(x.state, adapter.state)
    joined = native_end_ligation_view(x.state, adapter.state, ligated=True)
    geometry=AdapterLigationGeometry.known('single-strand',ready,
        statement='Published Results and Fig. 1A place ligation at native 3′-OH and exclude the '
                  'RNase T1-derived 3′-phosphate class. This local view omits bead association. '
                  'Adapter 5′ activation is unresolved.')
    x=op(g,'three_ligation',x,'Ligate the GnomeGen adapter to the native RNA 3′ end',S.LIGATION,
         reagent='Historical GnomeGen sRNA-seq kit; later route K02420-L',
         structural=(adapter,),geometry=geometry,state=joined,
         product='RNA with a sealed native-end junction plus possible unreacted components')
    if mode == 'nextseq':
        g.annotate(DetailView(
            'three_ligation', 'GnomeGen supply in the related patent',
            'CN105734053B names K02420s for this related preparation and SSV21124 '
            'for terminal tagging. The defining article leaves its NextSeq stock suffix open. '
            'The related patent also describes ethanol recovery after ligation. '
            'The defining study links ligation to RT without resolving that workup or exact adapter chemistry.',
            state=ready))
    rt_source = "Yu et al., published Materials and Methods (PMC7297374, lines 79 and 99)"
    g.annotate(DetailView(
        x.id, 'RT primer contact on the ligated RNA adapter',
        'The source primer binds the GnomeGen adapter. Its 3′ end faces the RNA to be copied. '
        'The paired columns are symbolic and give neither the primer bases nor its footprint length.',
        state=rt_contact_scene(x.state)))
    rt_primer=g.input('rt_primer','Source primer complementary to the 3′ adapter',K.OLIGO,
                      state=scene('RT primer','[adapter-complementary DNA primer]'))
    x=op(g,'rt',x,'Copy the 3′-adapted RNA from the adapter-complementary RT primer',S.REVERSE_TRANSCRIPTION,
         reagent='Historical source RT component; enzyme and conditions unassigned',
         structural=(rt_primer,),state=first_cdna_scene(retained_rna=x.state),
         product='Representative first cDNA and RNA/reagent companions; physical RNA fate unassigned')
    g.declare_reviewed_scope(('rt_primer', 'rt_reagent', 'rt'), rt_source)
    if mode=='nextseq':
        digestion_source = "Yu et al., Fig. 1A NextSeq path; " + SCRIPTSEQ_SOURCE
        degrader = g.input("rna_digest_reagent", "RNA-digesting contribution; study reagent unassigned",
                           K.CATALYST, source=digestion_source)
        digested = g.product("rna_digest_product", "First-strand cDNA with RNA digestion products",
                             K.MOLECULAR, state=first_cdna_scene(digested=True))
        g.react("digest_rt_rna", "Digest template RNA after first-strand synthesis",
                S.DIGESTION, ((x, R.TEMPLATE), (degrader, R.CATALYST)),
                (digested,), source=digestion_source)
        x = digested
        tag_template = Scene()
        tag_template.strand(
            "terminal-tagging oligo",
            [role("ScriptSeq terminal tag template"), role("degenerate annealing region")],
            mod3="blocked",
        )
        tto = g.input("terminal_tagging_oligo", "ScriptSeq v2 Terminal-Tagging oligo",
                      K.OLIGO, state=tag_template, inferred=True, source=SCRIPTSEQ_SOURCE)
        contact = Scene()
        terminal = Segment("cDNA terminal contact window", "XXXXX",
                           placeholder=True, inferred=True)
        annealing = Segment("TTO contact window", "xxxxx", placeholder=True, inferred=True)
        tag = role("5′ tag template")
        contact.strand("retained first strand", [
            *x.state.strands["first cDNA"].segs, terminal], mod3="OH")
        contact.anneal("terminal-tagging oligo", [tag, annealing], to="retained first strand",
                       pair=(annealing.name, terminal.name), unpaired=(tag.name,),
                       mod3="blocked")
        g.annotate(DetailView(
            x.id, "INFERRED — terminal tagging on the retained first strand",
            "The compatible ScriptSeq figure places the blocked oligo opposite the "
            "cDNA 3′ end. The free 5′ tag is the template for cDNA extension. "
            "The five placeholder columns are a representative window.",
            state=contact))
        polymerase = g.input("terminal_tagging_polymerase", "ScriptSeq terminal-tagging DNA polymerase",
                             K.CATALYST, inferred=True, source=SCRIPTSEQ_SOURCE)
        tagged = g.product("second_product", "Terminal-tagged first-strand cDNA and reaction companions",
                           K.MOLECULAR, state=tagged_first_cdna_scene(x.state), inferred=True)
        g.react("second", "INFERRED — extend the first-strand cDNA using the tag oligo as template",
                S.EXTENSION, ((x, R.TEMPLATE), (tto, R.STRUCTURAL), (polymerase, R.CATALYST)),
                (tagged,), source=SCRIPTSEQ_SOURCE)
        x = tagged
        x = clean(g, "cdna_clean", x, "Purify the tagged cDNA before PCR",
                  recovered_state=x.state)
        mix = g.input("pcr_reagent", "Study PCR enzyme and mixture, exact stock unresolved", K.CATALYST)
        fwd = g.input("pcr_f", "Study forward PCR primer, identity unresolved", K.OLIGO,
                      state=scene("forward primer", "[study forward primer]"))
        rev = g.input("pcr_r", "Study reverse PCR primer, identity unresolved", K.OLIGO,
                      state=scene("reverse primer", "[study reverse primer]"))
        _, copied_tail, tail_remainder, transcript, _ = x.state.strands["tagged cDNA"].segs
        reference = [
            Segment("unassigned library end on the RT-primer side", "X" * 8,
                    placeholder=True, inferred=True),
            copied_tail,
            Segment(tail_remainder.name, "T" * 5, inferred=True),
            Segment(transcript.name, "X" * 16, placeholder=True, inferred=True),
            Segment("unassigned library end on the ScriptSeq tag side", "X" * 8,
                    placeholder=True, inferred=True),
        ]
        duplex = Scene.duplex(reference, label="INFERRED — representative amplified cDNA duplex")
        duplex.note("top", "The poly(T) tract and copied transcript remain distinct intervals "
                    "from the retained first strand. The widths are schematic and the PCR "
                    "boundaries are unassigned.")
        amplified = g.product("pcr_product", "Amplified cDNA duplex class and PCR companions",
                              K.MOLECULAR, state=duplex, inferred=True)
        g.react("pcr", "Amplify the purified tagged first-strand cDNA (18 cycles)", S.PCR,
                ((x, R.TEMPLATE), (mix, R.CATALYST), (fwd, R.STRUCTURAL), (rev, R.STRUCTURAL)),
                (amplified,),
                source="Yu et al. published PMC7297374, library preparation Methods line 79",
                geometry=PCRGeometry.unavailable(
                    x.state,
                    reason=(f"{SCRIPTSEQ_SOURCE} establishes the tagged first-strand topology. "
                            "The study's RT primer was complementary to its GnomeGen adapter. "
                            "The study PCR primer identities and occupied contacts remain unresolved.")))
        x = amplified
        window = g.input('size_condition', 'Reported PCR-product selection windows: 250–350 bp or 300–500 bp',
                         K.SELECTION)
        selected = g.product('size_kept', 'Recovered PCR library for the selected sample',
                             K.MOLECULAR, state=x.state, inferred=True)
        excluded = g.product('size_waste', 'Material outside the applied size window', K.WASTE)
        g.react('size', 'The selected size fraction retains the amplified cDNA duplex', S.SELECTION,
                ((x, R.TEMPLATE), (window, R.SELECTION)), (selected, excluded),
                changes_molecule=False,
                reason='The published windows overlap. The applied window for an individual sample '
                       'and the isolation method remain unassigned.')
        g.discard(excluded, 'Outside the window used for the selected preparation.')
        x = selected
        x=qc(g,'quantify',x,'purified library quantity',
             'Library quantitation; assay and aliquot volume unassigned')
    else:
        x = op(g, "second", x, "Synthesize second-strand DNA using SMARTer kit 634837",
               reagent="Source-assigned SMARTer Stranded RNA-Seq kit 634837",
               product="Study-reported second-strand DNA with unresolved end architecture",
               reason=("Yu et al., Methods, assign second-strand synthesis after GnomeGen-adapter RT. "
                       "The SMARTer 634837 manual (050714), Fig. 2 and §§V.A–C, uses kit-specific "
                       "priming and template switching during first-strand synthesis before PCR. "
                       "The study handoff, enzyme and contacts on its adapter-primed cDNA remain unresolved."))
        x = op(g, "finish", x, "Prepare the HiSeq/NovaSeq sequencing library",
               product="Source HiSeq/NovaSeq library with unresolved end architecture",
               reason=("The historical kit uses indexed PCR and cleanup downstream of its own "
                       "first-strand cDNA. Their exact study application and order remain open "
                       "after the adapted second-strand step."))
    if mode=='nextseq':x=op(g,'storage',x,'Store the source library at −80 °C until use',S.THERMAL_TREATMENT,
        reagent='Source −80 °C storage condition',product='Stored NextSeq library preparation',state=x.state)
    if mode == 'nextseq':
        add_acquisition(g, x, 'nextseq', library_id='library')
    else:
        aliquots = []
        for instrument_mode in ('hiseq', 'novaseq'):
            instrument = ACQUISITIONS[instrument_mode][0]
            aliquots.append(g.product(instrument_mode + '_aliquot',
                                      'Prepared library allocated to ' + instrument,
                                      K.LIBRARY, state=x.state))
        remainder = g.product('unallocated_library_stock',
                              'Any prepared library outside the two acquisition allocations',
                              K.LIBRARY,state=x.state)
        graph_source = 'Yu et al. 2020, Methods lines 97–99 and Results line 314, PMC7297374'
        g.react('allocate_acquisitions', 'Allocate the same prepared library set to both runs',
                S.SPLIT, ((x, R.TEMPLATE),), (*aliquots,remainder), changes_molecule=False,
                source=graph_source,
                reason='The source identifies reuse of the library set. Withdrawn volumes and any stock remainder are unassigned.')
        g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,
                                  'No amount or downstream fate is assigned to any unallocated stock.'))
        g.declare_reviewed_scope(('allocate_acquisitions',), graph_source)
        for instrument_mode, aliquot in zip(('hiseq', 'novaseq'), aliquots):
            add_acquisition(g, aliquot, instrument_mode, library_id=instrument_mode + '_library')
    if mode == 'nextseq':
        g.declare_reviewed_scope(
            ('total_rna', 'rnase_reagent', 'rnase', 'polya_beads', 'capture',
             'three_ligation_adapter', 'three_ligation_reagent', 'three_ligation',
             'cdna_clean_condition', 'cdna_clean', 'pcr_reagent', 'pcr_f', 'pcr_r',
             'pcr', 'size_condition', 'size', 'storage_reagent', 'storage'),
            'Yu et al., published PMC7297374 Materials and Methods line 79. '
            'Scope covers reported operations and functional stocks while leaving native orders and '
            'the selected size window unassigned.')
        g.declare_reviewed_scope(
            ('rna_digest_reagent', 'digest_rt_rna', 'terminal_tagging_oligo',
             'terminal_tagging_polymerase', 'second'),
            'Yu et al. Figure 1A and Materials and Methods line 79; '
            + SCRIPTSEQ_SOURCE + ' for the conditional tagging mechanism.')
    g.add_source_item(SourceItem(
        'historical_library_junctions', 'Historical adapter, terminal-tagging and PCR junctions',
        'Yu et al. library preparation Methods name GnomeGen, ScriptSeq v2 and the later '
        'SMARTer route. Exact study stock revisions and all native contacts remain open.'))
    if mode == 'nextseq':
        g.add_source_item(SourceItem(
            'sample_size_window', 'Size-fraction assignment for the selected NextSeq deposit',
            'The Methods give general 250–350 and 300–500 bp windows. Results Figure 4A '
            'and Table 3 distinguish the first HeLa comparison at 250–350 and 350–450. '
            'GEO sample GSM2522818 does not identify a retained size fraction.'))
    else:
        g.add_source_item(SourceItem(
            'spike_workup', 'Assay-specific spike-in workup',
            'Supplementary Table S4A and Figures S3/S4 provide later spike-in analysis '
            'and gel evidence. The exact spike-template-to-library handoff remains open.'))
    g.add_source_item(SourceItem(
        'native_read_geometry', 'Native sequencing primer and index geometry',
        'The defining article and published S5 Figure identify the platform-specific read '
        'contexts. Figure 6M shows a spike read interval associated with the later platform '
        'runs. Native primer placement and index cycles remain open.'))
    return g


def add_acquisition(g, stock, mode, *, library_id):
    instrument, lengths = ACQUISITIONS[mode]
    sequencing_source = 'Yu et al. 2020, Methods and platform comparison, PMC7297374'
    lib = g.product(library_id, 'Library submitted to ' + instrument, K.LIBRARY, state=stock.state)
    device = g.input(mode + '_sequencing_device', instrument, K.CONDITION, source=sequencing_source)
    load = mode + '_load'
    g.react(load, 'Submit this preparation to ' + instrument, S.GENERIC,
            ((stock, R.TEMPLATE), (device, R.CONDITION)), (lib,), changes_molecule=False,
            source=sequencing_source)
    g.declare_reviewed_scope((device.id, load, lib.id), sequencing_source)
    archive = (
        ' GEO GSM2522818 identifies the matching HeLa NextSeq library as SRX2614223. '
        'The SRR5314571 descriptor lists one 301-base application read. The Methods report '
        '300 nt. The deposited length does not establish the instrument mask or the applied gel window.'
        if mode == 'nextseq' else
        ' The associated GSE84287 HiSeq X Ten runs SRR10058827 and SRR10058828 are paired '
        'and average 300 deposited bases per spot for these spike-in libraries. The SRR10058828 '
        'descriptor specifies two 150-base application reads. '
        'Published Table S4-A identifies HeLa_1 and HeLa_2 in this platform group. '
        'The Results report subsequent sequencing of these libraries on NovaSeq 6000.'
        if mode == 'hiseq' else
        ' GSE84287 RunInfo establishes the NextSeq and HiSeq X Ten deposits. '
        'Published Table S4-A separately reports NovaSeq results for HeLa_1 and HeLa_2. '
        'The Results identify these as the same libraries previously sequenced on HiSeq X Ten. '
        'The withdrawn amount and lane assignment are unreported.'
    )
    g.sequence(lib, SequencingPlan(
        acquired_roles=tuple(lengths), read_lengths=lengths,
        deposited_reads=(DEPOSITED[mode],) if mode in DEPOSITED else (),
        read_uses={'Read 1': 'Read through the upstream transcript sequence into the tail. '
                             'Trim poly(G) and adapters, then map the upstream sequence and '
                             'estimate tail length.'} if mode == 'nextseq'
                  else {'Read 1': 'Call poly(A) tails on end 1 and compare the spike-ins.'},
        limitation=f'Published {instrument} acquisition. Exact primers and acquired index roles remain open. '
                   'Poly(A) calls come from reading the complementary DNA. Analysis filters occur after acquisition.' + archive))

def protocol_graph():return protocol_graph_for()


def reported_spike_adapter_interval():
    view = Scene()
    tail = Segment('Final ten poly(A) bases', TAIL_WINDOW)
    adapter = Segment('Reported 3′ adapter interval', 'TGGAATTCTCGGGTGCCAAGGAACTCCAGT')
    view.strand('reported sequence', [tail, adapter],
                label='Fig. 6M reference in DNA read orientation')
    view.junction('reported sequence', tail.name, adapter.name, 'Tail-to-adapter boundary')
    return view


def render_page():
    from page import head, info
    from protocol_views import deposited_read_layouts, render_annotations

    parts = [head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
             '<p><a href="01_chem.html">Research notes</a></p>',
             info('Private schematic from the published Methods. The inferred ten-base poly(A) and '
                  'poly(T) windows show part of a representative molecule. Kit oligo orders and '
                  'the exact primer contacts remain open.'),
             info('The later HiSeq X Ten and NovaSeq panels show two acquisitions of the same '
                  'prepared library set. The Results describe sequencing that set again on NovaSeq.')]
    nextseq = protocol_graph_for('nextseq')
    later = protocol_graph_for('hiseq')
    primary = nextseq.sequencing['library']
    parts.extend(('<h2>Sequencing readout</h2>',
                  '<p>Read 1 starts on the transcript side and runs toward the tail. The '
                  'upstream transcript sequence identifies the RNA. The poly(T) tract on '
                  'the first cDNA strand yields poly(A) base calls. The NextSeq 500 Methods '
                  'report one 300-base read.</p>',
                  panel(nextseq.materials['library'].state.rows(),
                        caption='INFERRED — size-selected NextSeq library region. On the first '
                                'cDNA strand, Read 1 traverses the copied transcript toward '
                                'the poly(T) tract, from right to left in this view. Exact '
                                'primer and index contacts remain open.'),
                  '<p>The matched NextSeq archive records one 301-base read. '
                  '<a href="https://www.ebi.ac.uk/ena/browser/view/SRR5314571">HeLa_PolyA_seq_1 archive</a></p>',
                  '<p>For the published route, the RT primer is complementary to the 3′ adapter. '
                  'The submission record for HeLa_PolyA_seq_1 describes an RT primer with a '
                  '5′ adapter and randomized hexamer. The diagram follows the paper; the '
                  'native primer order remains unresolved.</p>',
                  '<h2>From the recovered poly(A) fragments to the NextSeq library</h2>',
                  workflow_panel(workflow_from_protocol_graph(
                      nextseq, 'size_kept', stop_steps={'capture'},
                      omit_unchanged={'cdna_clean'})),
                  '<details><summary>Read 1 handling and deposited length</summary>',
                  read_spec_table((read_spec('Read 1', primary.read_lengths['Read 1'],
                                             primary.read_uses['Read 1'], 'include'),)),
                  deposited_read_layouts(primary),
                  '</details>',
                  '<details><summary>Full NextSeq preparation</summary>',
                  workflow_panel(workflow_from_protocol_graph(nextseq, 'library')),
                  '</details>',
                  '<details><summary>Conditional NextSeq library contacts</summary>',
                  render_annotations(nextseq, AnnotationSlot.AFTER_WORKFLOW),
                  '</details>',
                  '<details><summary>Separate HiSeq X Ten and NovaSeq preparation</summary>',
                  '<p>The later HiSeq X Ten runs use 150-base mates and the NovaSeq 6000 runs '
                  'use 250-base mates. Their poly(A) analysis uses Read 1. The contribution of '
                  'Read 2 to the reported analysis remains open.</p>',
                  workflow_panel(workflow_from_protocol_graph(later, 'hiseq_library'),
                                 caption='HiSeq X Ten · paired 150 nt'),
                  workflow_panel(workflow_from_protocol_graph(
                      later, 'novaseq_library', stop_steps={'allocate_acquisitions'}),
                      caption='NovaSeq 6000 · paired 250 nt'),
                  render_annotations(later, AnnotationSlot.AFTER_WORKFLOW),
                  '</details>',
                  '<details><summary>Published spike-in read reference</summary>',
                  panel(reported_spike_adapter_interval().rows(),
                        caption='HiSeq X Ten and NovaSeq spike-in reference, published Fig. 6M'),
                  info('Fig. 6M prints the first 30 adapter bases after the final ten poly(A) bases. '
                       'The panel records the article’s read reference. The complete ordered oligo, '
                       'terminal modifications and exact RT primer contact remain open.'),
                  '</details>'))
    return '\n'.join((*parts, '</main>'))


def selftest():
    from checks import Check
    c=Check();a=protocol_graph();b=protocol_graph_for('hiseq');d=protocol_graph_for('novaseq')
    c('NextSeq capture takes the library aliquot selected after fragmentation',
      (a.steps['allocate_library_rna'].inputs[0].material, a.steps['capture'].inputs[0].material),
      ('rnase_product', 'selected_rna_input'))
    c('HeLa library allocation precedes fragmentation',
      tuple(graph.steps['rnase'].inputs[0].material for graph in (b, d)),
      ('selected_rna_input', 'selected_rna_input'))
    c('NextSeqhasnoinventedspike','spike'in a.steps,False)
    c('LaterRNAspikeaddedaftercapture',b.steps['spike'].inputs[0].material,'poly_kept')
    c('Both high-throughput runs consume aliquots of the one prepared stock',
      (tuple(b.steps['allocate_acquisitions'].outputs),
       b.steps['hiseq_load'].inputs[0].material,
       b.steps['novaseq_load'].inputs[0].material),
      (('hiseq_aliquot', 'novaseq_aliquot', 'unallocated_library_stock'), 'hiseq_aliquot', 'novaseq_aliquot'))
    c('Laterrouteavoidseighteencycleinheritance','pcr'in b.steps,False)
    c('NextSeqcDNApurifiedbeforePCR',a.steps['pcr'].inputs[0].material,'cdna_clean_kept')
    c('PhysicalnonretainedRNAremoved',a.terminals['poly_removed'].disposition,Disposition.DISCARD)
    c('Incompletecommercialchemistrypreventspublication',bool(d.publication_problems()),True)
    c.report()
if __name__=='__main__':selftest()
