"""Cappable-seq: protocol-owned source-qualified chemistry graph and schematic page."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Scene, Segment, feature, revcomp
import illumina as il
from protocol_graph import (
    AnnotationSlot, DepositedReadLayout, DetailView, Disposition,
    InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan,
    SourceItem, SourceCoverage, SourceDiscrepancy, SourceClaim, StepKind as S, Terminal,
)
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from seqprimers import custom, diagram, locate

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled', product=None, structural=(), state=None, source=None, geometry=None):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION, S.LIGATION, S.DEPHOSPHORYLATION, S.PHOSPHORYLATION}
    stock = g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, R.CATALYST if catalyst else R.CONDITION)]
    inputs.extend((a, R.STRUCTURAL) for a in structural)
    kwargs = {'source': source} if source else {}
    if kind == S.MAGIC:
        kwargs['reason'] = 'Source operation established; exact molecular transition/kit internals unassembled. No accepted absence claim.'
    if kind == S.REVERSE_TRANSCRIPTION and not structural:
        inputs.append((g.input(key + '_primer', 'Source RT primer; geometry unassembled', K.OLIGO, state=scene(key + '_primer', '[source RT primer]')), R.STRUCTURAL))
    if geometry is not None:
        kwargs['geometry'] = geometry
    y = g.product(key + '_product', product or label + '; physical companions retained until separation', K.MOLECULAR,
                  state=state, source=source, inferred=bool(source))
    g.react(key, label, kind, inputs, (y,), **kwargs); return y

def clean(g, key, x, label, *, recovered_state=None):
    condition = g.input(key + '_condition', label, K.CONDITION)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified',
                     K.MOLECULAR, state=recovered_state)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste))
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept

def qc(g, key, x, label):
    kept = g.product(key + '_kept', 'Source retained preparation', K.MOLECULAR)
    assay = g.product(key + '_aliquot', 'Separate analytical aliquot; no return to library assumed', K.QC)
    g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (kept, assay))
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Source analytical aliquot.')); return kept

def aliquot(g,key,x,label):
    take=g.product(key+'_used',label,K.MOLECULAR);rest=g.product(key+'_rest','Physical unused remainder; no downstream assignment',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(take,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Retained outside selected path; not computationally discarded.'));return take

CAPPABLE_DEPOSITS = tuple(
    DepositedReadLayout(run, (("Read 1", 101),), f"https://www.ebi.ac.uk/ena/browser/view/{run}")
    for run in ("ERR930221", "ERR930222")
)


def finish(g, x, *, enriched):
    indexed_strand = x.state.strands['indexed daughter']
    retained_duplex = Scene.duplex(
        list(indexed_strand.segs),
        label='INFERRED — retained indexed daughter from the historical kit reference',
        unpaired=tuple(part.name + "'" for part in indexed_strand.segs if part.is_role_token()),
    )
    retained_duplex.note('top', 'The selected duplex carries the earlier primer-derived regions. '
                                 'The native kit revision and assigned index remain open.')
    lib=g.product('library','Source physical sequencing preparation; complete molecular endpoints unassembled',K.LIBRARY,state=retained_duplex)
    acquisition = 'Published PMC4782308, RNA sequencing library prep, line 178'
    platform = g.input('miseq', 'Illumina MiSeq with v3 reagent kit', K.CONDITION,
                       source=acquisition)
    g.react('interface', 'Submit the E. coli MG1655 library to the MiSeq', S.GENERIC,
            ((x, R.TEMPLATE), (platform, R.CONDITION)), (lib,),
            changes_molecule=False, source=acquisition)
    g.declare_reviewed_scope(('library', platform.id, 'interface'), acquisition)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',),
        read_lengths={'Read 1': 100},
        read_uses={'Read 1': 'include'},
        deposited_reads=CAPPABLE_DEPOSITS if enriched else (),
        limitation='Published E. coli MG1655 MiSeq v3 single-end acquisition. '
                   'PRJEB9717 also contains the separate mouse microbiome library; the '
                   'E. coli platform and read length apply only to the MG1655 route. '
                   'Published E. coli processing names a Cutadapt 3′ search string whose first 21 bases '
                   'match the conditional NEBNext SR adapter shown here. Historical occupied primer sites '
                   'and index acquisition remain unassigned.',
    ))
    g.add_source_item(SourceItem(
        'pending', 'Native small-RNA kit assignment and sequencing contacts',
        'The defining Methods name the NEBNext Small RNA Library Prep kit without a '
        'catalogue number. NEB Expressions Issue I (2018), p. 14, names E7330 in '
        'its later Cappable-seq procedure; a separate NEB PDF export names E7300. '
        'These are reference assignments. The study kit edition, occupied PCR and '
        'sequencing contacts, and index acquisition remain open.'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'library',
        'Reviewed 2026-12-20: published Methods (PMC4782308 lines 150–190) and the complete '
        'Additional file 1 Supplemental text (Notes A–D, figure legends, Table S2). The Methods '
        'name only the standard NEBNext Small RNA Library Prep kit and 15 PCR cycles; no '
        'study modification is described. Under the 2026-12-20 rule for standard vendor '
        'chemistry, the November 2015 NEBNext Multiplex Small RNA manual supplies the inferred '
        'adapters, SR RT primer, SR PCR primer and index-primer family, marked inferred with the '
        'kit named. The study index member and index acquisition remain open questions.'))
    if enriched:
        g.annotate(SourceDiscrepancy(
            'interface', 'Reported and deposited read length differ',
            (SourceClaim('Ettwiller et al. 2016, Methods, RNA sequencing library prep',
                         'MiSeq single reads of 100 bases using V3 reagent kit'),
             SourceClaim('SRA ERR930221 and ERR930222 run records',
                         'one populated read per spot, 101 bases, zero length deviation')),
            'Read 1 is declared at the published 100 bases; the 101-base deposits are listed with the archived runs.',
            'Both values are shown; the deposits are the archived enriched MG1655 runs.',
            'Whether a 101st cycle was acquired and reported as 100, or another cause, is not stated.'))
    return g

SOURCE='Published PMC4782308 Methods150–190 and Supplementary Note A opening; selected E.coli route only.'
def rna_end(name, modification):
    view = Scene()
    view.strand(name, [Segment("RNA body", "[RNA]", placeholder=True)],
                mod5=modification)
    return view


def cap_rna(g, rna):
    donor = g.input("cap_donor", "3′-desthiobiotin-TEG-GTP", K.MOLECULAR)
    catalyst = g.input("cap_enzyme", "Vaccinia capping enzyme", K.CATALYST)
    buffer = g.input("cap_buffer", "VCE buffer with S-adenosyl methionine", K.CONDITION)
    capped = g.product(
        "cap_product", "Tagged RNA classes plus unreacted RNA and reagent companions",
        K.MOLECULAR, state=rna_end("Representative labeled RNA", "desthiobiotin cap"),
    )
    g.react("cap", "Label reactive 5′ di- and triphosphorylated RNA",
            S.CHEMICAL_CONVERSION, ((rna, R.TEMPLATE), (donor, R.STRUCTURAL),
                                    (catalyst, R.CATALYST), (buffer, R.CONDITION)),
            (capped,))
    return capped


def remove_cap(g, rna):
    enzyme = g.input("rpph_reagent", "RppH", K.CATALYST)
    buffer = g.input("rpph_buffer", "ThermoPol buffer", K.CONDITION)
    decapped = g.product(
        "rpph_product", "RNA reaction mixture with representative decapped class",
        K.MOLECULAR, state=rna_end("Representative decapped RNA", "monophosphate"),
    )
    g.react("rpph", "Remove the introduced tag-bearing cap", S.DIGESTION,
            ((rna, R.TEMPLATE), (enzyme, R.CATALYST), (buffer, R.CONDITION)),
            (decapped,))
    edta = g.input("rpph_edta", "EDTA", K.CONDITION)
    quenched = g.product("rpph_quenched", "Quenched RNA reaction mixture", K.MOLECULAR,
                        state=decapped.state)
    g.react("rpph_stop", "Stop RppH reaction with EDTA and heat", S.QUENCHING,
            ((decapped, R.TEMPLATE), (edta, R.CONDITION)), (quenched,))
    return quenched


def capture(g,key,x):
    stock = g.input(key + '_stock', 'Hydrophilic streptavidin magnetic beads', K.MOLECULAR)
    washed = clean(g, key + '_prep_b', stock, 'Wash bead stock twice with low-salt buffer B')
    washed = clean(g, key + '_prep_a', washed, 'Wash bead stock twice with high-salt buffer A')
    buffer_a = g.input(key + '_resuspension', 'Buffer A', K.CONDITION)
    beads = g.product(key + '_beads', 'Prepared bead suspension, 30 µL aliquot', K.SELECTION)
    g.react(key + '_prepare', 'Resuspend beads in buffer A at their original concentration',
            S.GENERIC, ((washed, R.TEMPLATE), (buffer_a, R.CONDITION)), (beads,),
            changes_molecule=False)
    kept = g.product(key + '_bound', 'Desthiobiotin-cap-associated RNA on beads', K.MOLECULAR)
    unbound = g.product(key + '_unbound', 'Physical nonretained fraction', K.WASTE)
    g.react(key, 'Capture RNA on streptavidin beads for 20 min at room temperature',
            S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (beads, R.SELECTION)), (kept, unbound))
    g.discard(unbound, 'Separated capture supernatant.')
    kept = clean(g, key + '_wash_a', kept, 'Wash captured beads twice with buffer A')
    kept = clean(g, key + '_wash', kept, 'Wash captured beads twice with buffer B')
    competitor = g.input(key + '_biotin', 'Free biotin competitor, 1 mM', K.MOLECULAR)
    buffer_b = g.input(key + '_elution_buffer', '30 µL buffer B', K.CONDITION)
    eluate = g.product(key + '_elute_kept', 'Recovered RNA eluate', K.MOLECULAR)
    residue = g.product(key + '_elute_waste', 'Bead residue separated from eluate', K.WASTE)
    g.react(key + '_elute', 'Competitively elute RNA for 20 min at room temperature', S.EXTRACTION,
            ((kept, R.TEMPLATE), (competitor, R.STRUCTURAL), (buffer_b, R.CONDITION)),
            (eluate, residue))
    g.discard(residue, 'Excluded from the recovered RNA preparation.')
    g.declare_reviewed_scope(tuple(key + suffix for suffix in (
        '_stock', '_prep_b', '_prep_b_condition', '_prep_a', '_prep_a_condition',
        '_resuspension', '_prepare', '', '_wash_a', '_wash_a_condition',
        '_wash', '_wash_condition', '_biotin', '_elution_buffer', '_elute',
    )), 'Published PMC4782308, Enrichment of RNA, line 170')
    return eluate

KIT_REFERENCE = ('NEB E7300/E7330 manual v3.0, November 2015, pp. 5–7, 16–17 and 20. '
                 'Conditional kit-family reference; the study revision is unassigned.')
RNA = Segment('RNA insert', '[transcript-derived RNA]', placeholder=True)
ADAPTER_3 = Segment('3′ SR adapter', il.TRIM_SEEN_IN_READ1[:21], inferred=True)
ADAPTER_5 = Segment('5′ SR adapter', il.TRUSEQ_SMALL_RNA_RA5.replace('T', 'U'), inferred=True)
RT_PRIMER = Segment('SR RT primer', revcomp(ADAPTER_3.top), inferred=True)


def kit_adapter_3_view():
    view = Scene()
    view.strand('adapter', [ADAPTER_3], mod5='rApp', mod3='NH2')
    view.ligation_end('adapter', ADAPTER_3.name, kind='single-strand',
                      polarity='5-prime', owner='adapter')
    return view


def kit_acceptor():
    ends = Scene()
    ends.strand('RNA', [RNA], mod5='P', mod3='OH',
                label='INFERRED — compatible decapped RNA class')
    ends.ligation_end('RNA', RNA.name, kind='single-strand', polarity='3-prime', owner='substrate')
    return ends


def kit_3prime_geometry(adapter=None, acceptor=None):
    return AdapterLigationGeometry.known(
        'single-strand', kit_adapter_3_view() if adapter is None else adapter,
        kit_acceptor() if acceptor is None else acceptor,
        statement='Conditional kit-family reaction of a compatible RNA 3′ hydroxyl and the '
                  'preadenylated adapter 5′ end.')


def kit_rna_view(*, primed=False, five_prime=False):
    view = Scene()
    parts = [ADAPTER_5, RNA, ADAPTER_3] if five_prime else [RNA, ADAPTER_3]
    view.strand('RNA', parts, mod5='' if five_prime else 'P', mod3='NH2')
    view.junction('RNA', RNA.name, ADAPTER_3.name)
    view.strand('free adapter', [ADAPTER_3], label='Excess 3′ SR adapter', mod5='rApp', mod3='NH2')
    if five_prime:
        view.junction('RNA', ADAPTER_5.name, RNA.name)
    if primed:
        view.anneal('retained primer', [RT_PRIMER], to='RNA',
                    pair=(RT_PRIMER.name, ADAPTER_3.name))
        view.anneal('blocking primer', [RT_PRIMER], to='free adapter',
                    pair=(RT_PRIMER.name, ADAPTER_3.name))
    return view


def kit_5prime_geometry():
    ends = kit_rna_view(primed=True)
    ends.strand('5′ adapter', [ADAPTER_5], mod3='OH')
    ends.ligation_end('RNA', RNA.name, kind='single-strand', polarity='5-prime', owner='substrate')
    ends.ligation_end('5′ adapter', ADAPTER_5.name, kind='single-strand', polarity='3-prime', owner='adapter')
    return AdapterLigationGeometry.known(
        'single-strand', ends,
        statement='Conditional joining of the RNA 5′ monophosphate after RppH to the adapter '
                  '3′ hydroxyl. Primer-bound excess DNA adapter remains in the tube.')


def kit_cdna_view():
    view = Scene()
    view.strand('selected first-strand cDNA',
                [RT_PRIMER, Segment('RNA insert copy', '[insert cDNA]', placeholder=True),
                 Segment('copy of 5′ SR adapter', revcomp(ADAPTER_5.top.replace('U', 'T')),
                         inferred=True)])
    return view


SR_FORWARD_SITE = 'GTTCAGAGTTCTACAGTCCGA'
SR_FORWARD_TAIL = il.P5
SR_FORWARD_SOURCE = KIT_REFERENCE + ' PCR step 15 and SR primer specification p. 25.'


def sr_forward_primer():
    return (
        Segment('SR PCR primer 5′ tail', SR_FORWARD_TAIL, inferred=True),
        Segment('SR PCR primer 3′ tract', SR_FORWARD_SITE, inferred=True,
                note='Vendor prints a phosphorothioate bond before the final A.'),
    )


def kit_forward_extension():
    template_view = kit_cdna_view()
    template = Construct(template_view.strands["selected first-strand cDNA"].segs,
                         name="Selected cDNA copied through the 5′ SR adapter")
    primer = Construct(sr_forward_primer(), name="Reference SR forward PCR primer")
    return PrimerExtension(template, primer, len(SR_FORWARD_SITE),
                           statement="Conditional local contact and extension on the "
                                     "November 2015 NEB kit-family first strand.")


def protocol_graph_for(enriched=True):
    g=ProtocolGraph('Cappable-seq enriched'if enriched else'Cappable-seq independent unenriched control',authority=SOURCE,representation='published_instance')
    x=g.input('rna','3ug E.coli totalRNA after FastRNABlue/DNaseI/Megaclear; includes diverse5primeendclasses',K.MOLECULAR,primary=True)
    x=qc(g,'rin',x,'Separate Bioanalyzer integrity assay; sourceRIN9')
    g.declare_reviewed_scope(('rna', 'rin'),
                             'Published PMC4782308, Growth of E. coli and isolation of total RNA, lines 156–160')
    x=cap_rna(g,x)
    x=clean(g,'cap_clean',x,'Zymo RNA CleanConcentrator5 >=200nt,4washes;100ul lowTE eluate')
    g.declare_reviewed_scope(('cap_donor', 'cap_enzyme', 'cap_buffer', 'cap', 'cap_clean_condition', 'cap_clean'),
                             'Published PMC4782308, Desthiobiotin-GTP capping of E. coli RNA, line 160')
    x=op(g,'fragment',x,'100ulRNA+2.5ul10xPNKbuffer;94C5min',S.THERMAL_TREATMENT,reagent='Source thermal fragmentation buffer; not nuclease stock',product='Fragmented RNA with tagged original5primeends and newlygeneratedRNAends plus companions; fullenddistributionunassembled')
    x=clean(g,'fragment_clean',x,'180ul AMPure+420ulEtOH;2x80percentwash;100ul eluate')
    x=aliquot(g,'pnk_input',x,'75ul of100ul fragmented RNA for PNK;25ul remainder')
    x=op(g,'pnk',x,'75ulRNA+8.2ul10xbuffer+4ul ATP-free T4PNK;15min; temperatureunassigned',S.DEPHOSPHORYLATION,reagent='ATP-free T4PNK prepared by dialysis; no ATP-driven5primekinase assigned',product='Source3prime-phosphatase-treatedRNA mixture; unreacted/carryover retained')
    g.declare_reviewed_scope(('fragment_reagent', 'fragment', 'fragment_clean_condition', 'fragment_clean',
                              'pnk_input', 'pnk_reagent', 'pnk'),
                             'Published PMC4782308, Enrichment of RNA, line 168')
    if enriched:
        x=aliquot(g,'capture_input',x,'50ul of PNK mixture to firstcapture; remainder unassigned')
        x=capture(g,'capture1',x)
        x=clean(g,'capture1_clean',x,'AMPure1.8x plus ethanol1.5x resultingmix;2x80percentwash;60ul eluate')
        x=aliquot(g,'capture2_input',x,'30ul of60ul firstcapture eluate tosecondcapture;30ul remainder')
        x=capture(g,'capture2',x)
        x=clean(g,'capture2_clean',x,'AMPure recovery;30ul lowTE eluate')
        g.declare_reviewed_scope(('capture_input', 'capture1_clean_condition', 'capture1_clean',
                                  'capture2_input', 'capture2_clean_condition', 'capture2_clean'),
                                 'Published PMC4782308, Enrichment of RNA, line 170')
    else:
        x=op(g,'control_workup',x,'Independent control omits streptavidin capture; intermediate physical allocation/workup not reconstructed',reagent='Published control sameconditions except streptavidincapture omitted; no invented enriched-route aliquots',product='Unenriched physical control RNA for source downstream RppH; workup volumes unassembled')
    x=remove_cap(g,x)
    x=clean(g,'rpph_clean',x,'AMPure recovery to20ul',recovered_state=kit_acceptor())
    g.declare_reviewed_scope(('rpph_reagent', 'rpph_buffer', 'rpph', 'rpph_edta', 'rpph_stop',
                              'rpph_clean_condition', 'rpph_clean'),
                             'Published PMC4782308, Enrichment of RNA, line 170')
    ra3 = g.input('kit_adapter_3', 'NEBNext 3′ SR adapter from the reference kit', K.ADAPTER,
                  state=kit_adapter_3_view(), inferred=True, source=KIT_REFERENCE)
    x = op(g, 'kit_ligate_3', x, 'INFERRED — attach the 3′ adapter', S.LIGATION,
           reagent='3′ adapter ligation mix in the historical kit reference',
           structural=(ra3,), source=KIT_REFERENCE, state=kit_rna_view(),
           geometry=kit_3prime_geometry(ra3.state,x.state))
    primer_view = Scene()
    primer_view.strand('primer', [RT_PRIMER])
    rt_primer = g.input('kit_rt_primer', 'NEBNext SR RT primer from the reference kit', K.OLIGO,
                        state=primer_view, inferred=True, source=KIT_REFERENCE)
    x = op(g, 'kit_prime', x, 'INFERRED — anneal RT primer and block excess adapter',
           S.HYBRIDIZATION, reagent='Kit reference annealing conditions', structural=(rt_primer,),
           state=kit_rna_view(primed=True), source=KIT_REFERENCE)
    ra5_view = Scene()
    ra5_view.strand('adapter', [ADAPTER_5], mod3='OH')
    ra5 = g.input('kit_adapter_5', 'NEBNext 5′ SR adapter from the reference kit', K.ADAPTER,
                  state=ra5_view, inferred=True, source=KIT_REFERENCE)
    x = op(g, 'kit_ligate_5', x, 'INFERRED — attach the 5′ adapter', S.LIGATION,
           reagent='5′ adapter ligation mix in the historical kit reference',
           structural=(ra5,), source=KIT_REFERENCE, state=kit_rna_view(primed=True, five_prime=True),
           geometry=kit_5prime_geometry())
    reverse_transcriptase = g.input('kit_rt_reagent', 'Kit-family reverse transcriptase',
                                   K.CATALYST, inferred=True, source=KIT_REFERENCE)
    extension = kit_forward_extension()
    cdna = g.product('kit_rt_product', 'Selected first-strand cDNA with other RT reaction material',
                     K.MOLECULAR, state=kit_cdna_view(), chemical_state=extension.template, inferred=True, source=KIT_REFERENCE)
    g.react('kit_rt', 'INFERRED — extend the retained adapter-bound RT primer',
            S.REVERSE_TRANSCRIPTION,
            ((x, R.TEMPLATE), (x, R.SELF_PRIMER), (reverse_transcriptase, R.CATALYST)),
            (cdna,), source=KIT_REFERENCE)
    primer_view = Scene()
    primer_view.strand('SR PCR primer', list(extension.primer))
    forward = g.input('pcr_forward', 'NEBNext SR PCR primer from the 2015 reference kit',
                      K.OLIGO, state=primer_view, chemical_state=extension.primer,
                      inferred=True, source=SR_FORWARD_SOURCE)
    reverse_primer = Construct([
        Segment('P7 arm', il.P7, inferred=True),
        Segment('Index window', 'NNNNNN', placeholder=True, inferred=True,
                feature=feature('cappable_index', 'sample_index', 'unknown')),
        Segment('Index primer adapter arm', il.TRUSEQ_READ2, inferred=True,
                note='Vendor prints a phosphorothioate bond before the final T.'),
    ], name='November 2015 NEB index-primer family')
    reverse_view = Scene()
    reverse_view.strand('index primer', list(reverse_primer))
    reverse_source = KIT_REFERENCE + ' Index 1–12 primer specification, pp. 33–34.'
    reverse = g.input('pcr_reverse', 'NEB reference index-primer family; study member unassigned',
                      K.OLIGO, state=reverse_view, chemical_state=reverse_primer, inferred=True, source=reverse_source)
    polymerase = g.input('pcr_reagent', 'Source kit PCR mix; exact formulation unassigned', K.CATALYST)
    copy = extension.product('Conditional initial SR forward-primer copy')
    first_cycle = Scene()
    first_cycle.strand('forward copy', list(copy), label=copy.name)
    cycle_mix = g.product('first_cycle_mix', 'Representative initial copy alongside the first cDNA',
                           K.MOLECULAR, state=first_cycle, chemical_state=copy, inferred=True)
    pcr_inputs = ((forward, R.STRUCTURAL), (reverse, R.STRUCTURAL), (polymerase, R.CATALYST))
    g.react('sr_forward_extension', 'INFERRED — make the SR forward-primer copy within the library PCR',
            S.EXTENSION, ((cdna, R.TEMPLATE), *pcr_inputs), (cycle_mix,),
            geometry=extension, source=SR_FORWARD_SOURCE)
    indexed_contact = PrimerExtension(copy, reverse_primer, len(ADAPTER_3.top),
                                      statement='Conditional 3′ contact on the copied RT-primer interval.')
    g.annotate(DetailView(cycle_mix.id, 'INFERRED — index-primer contact on the initial forward copy',
                          'The terminal 21 bases shared by the November 2015 kit primers pair across the '
                          'copied RT-primer end. Upstream contacts, the kit revision and the '
                          'study index member remain unassigned.', state=indexed_contact.rows()))
    indexed_copy = indexed_contact.product('Conditional SR indexed daughter strand')
    daughter_view = Scene()
    daughter_view.strand('initial first strand', list(extension.template), label=extension.template.name)
    daughter_view.strand('SR forward copy', list(copy), label=copy.name)
    daughter_view.strand('indexed daughter', list(indexed_copy), label=indexed_copy.name)
    daughter = g.product('indexed_cycle_mix', 'Conditional indexed daughter and earlier DNA strands',
                         K.MOLECULAR, state=daughter_view, chemical_state=indexed_copy,
                         inferred=True)
    g.react('sr_index_extension', 'INFERRED — extend the index primer within the library PCR',
            S.EXTENSION, ((cycle_mix, R.TEMPLATE), *pcr_inputs), (daughter,),
            geometry=indexed_contact, source=reverse_source)
    x = g.product('pcr_product', 'Amplified library mixture with the conditional indexed lineage',
                  K.MOLECULAR, state=daughter_view, inferred=True)
    g.react('pcr', 'Amplify the Cappable-seq library for 15 cycles total', S.PCR,
            ((daughter, R.TEMPLATE), *pcr_inputs), (x,),
            geometry=StrandPCRGeometry(
                daughter.state,
                (
                    PCRStrandContact('initial first strand', forward.id,
                                     extension.primer, extension.anneal_nt),
                    PCRStrandContact('SR forward copy', reverse.id,
                                     indexed_contact.primer, indexed_contact.anneal_nt),
                ),
                'These contacts apply to the retained November 2015 kit-family reference strands. '
                'The exact study primer stock, native occupancy and full amplification geometry '
                'remain open.'))
    g.declare_reviewed_scope((
        'kit_adapter_3', 'kit_ligate_3_reagent', 'kit_ligate_3', 'kit_rt_primer',
        'kit_prime_reagent', 'kit_prime', 'kit_adapter_5', 'kit_ligate_5_reagent',
        'kit_ligate_5', 'kit_rt_reagent', 'kit_rt',
    ), KIT_REFERENCE)
    g.declare_reviewed_scope(('pcr_forward', 'sr_forward_extension'), SR_FORWARD_SOURCE)
    g.declare_reviewed_scope(('pcr_reverse', 'sr_index_extension'), reverse_source)
    g.declare_reviewed_scope(('pcr_reagent', 'pcr'), SOURCE)
    return finish(g, x, enriched=enriched)
PAGE_FILE = 'cappable-seq.html'


def protocol_graph():
    return protocol_graph_for()


def reference_read_start(library):
    """Relate the historical kit adapter to the expected transcript boundary."""
    construct = Construct(library.strands['top'].segs, name='Selected indexed library interval')
    primer = custom(
        'Read 1', 'Conditional SR adapter contact', ADAPTER_5.top.replace('U', 'T'),
        KIT_REFERENCE + '; NEB small-RNA library trimming FAQ.',
        'Only the adapter-complementary contact is represented.',
    )
    return construct, primer, locate(construct, primer)


def render_page():
    from chemdraw import MolecularState, Workflow, panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    construct, primer, landing = reference_read_start(graph.materials['library'].state)
    if landing is None or 'RNA insert copy' not in landing.reads_from:
        raise ValueError('The conditional SR contact must read directly into the copied RNA')
    start = graph.materials['rpph_clean_kept']
    retained = Workflow(MolecularState('Decapped primary transcripts with a 5′ monophosphate',
                                       tuple(start.state.rows())), track_graph=False)
    for endpoint, title, caption in (
        ('kit_ligate_5_product', 'Connect both adapters to the recovered RNA',
         'INFERRED — the 5′ SR adapter joins immediately upstream of the retained transcript start.'),
        ('kit_rt_product', 'Copy the adapter-bearing RNA',
         'The selected cDNA copy retains the RNA-start boundary and the adapter-derived regions.'),
        ('library', 'Amplify and recover the indexed library',
         'INFERRED — the NEBNext kit reference carries the same insert boundary into the enriched library.'),
    ):
        retained.react(title, graph.materials[endpoint].state.rows(), name=title, note=caption)
    from protocol_views import assemble_page
    return assemble_page(graph, [
        head('Cappable-seq — E. coli enriched library'),
        '<main class="wrap" data-protocol-complete="true"><h1>Cappable-seq — E. coli enriched library</h1>',
        '<p>Cappable-seq marks bacterial primary transcripts by capping their 5′ triphosphate ends '
        'with desthiobiotin-GTP, enriches them on streptavidin, and removes the cap again so the '
        'transcription start can be ligated to the small-RNA adapter. The first base of Read 1 '
        'then marks the transcription start site. The page follows the enriched E. coli MG1655 library.</p>',
        info('<a href="https://doi.org/10.1186/s12864-016-2539-z">Ettwiller et al. (2016)</a>. '
             'INFERRED — adapter, RT-primer and PCR-primer views come from the November 2015 '
             'NEBNext Multiplex Small RNA manual for the kit named in the Methods. The study '
             'index member and index acquisition remain open. '
             '<a href="#sequencing-readout">Sequencing readout</a>'),
        AnnotationSlot.INTRO,
        '<h2>From primary transcripts to the indexed library</h2>',
        '<p>Vaccinia capping enzyme adds desthiobiotin-GTP only to 5′ di- and triphosphate '
        'ends, so processed RNA stays unlabelled. Two streptavidin captures select the tagged '
        'RNA, and RppH removes the tag-bearing cap to leave a 5′ monophosphate at the '
        'transcription start. That decapped RNA enters the small-RNA library route below.</p>',
        '<details><summary>Capping, streptavidin selection and decapping</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'rpph_clean_kept')),
        '</details>',
        workflow_panel(retained),
        '<details><summary>Full retained preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>After adapter trimming, the first aligned base of Read 1 is a candidate RNA 5′ start. '
        'The SR sequencing primer contact ends immediately before the copied RNA. The paper '
        'describes 100-base single-end MiSeq reads; the two enriched MG1655 runs store 101 bases '
        'per spot. The index acquisition remains unassigned.</p>',
        diagram(construct, (primer,), caption='INFERRED — NEBNext reference contact immediately before '
                                             'the copied RNA start. The study primer stock remains open.'),
        read_spec_table((
            read_spec('Read 1', plan.read_lengths['Read 1'],
                      'Map the retained RNA 5′ end to identify the transcription start site.',
                      'include'),
        ), plan.limitation),
        '<details><summary>Archived run lengths</summary>',
        deposited_read_layouts(plan),
        '</details>',
        '</section>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<p><a href="01_cappable-seq.html">Research notes and source scope</a></p>',
        '</main>',
    ], collapse_detail_views=True)

def selftest():
    from checks import Check
    c=Check();a=protocol_graph();b=protocol_graph_for(False)
    c('PNK actual75ul aliquot',a.steps['pnk'].inputs[0].material,'pnk_input_used')
    c('First capture actual50ul aliquot',a.steps['capture1'].inputs[0].material,'capture_input_used')
    c('Second capture actual halfeluate',a.steps['capture2'].inputs[0].material,'capture2_input_used')
    c('Capturewashes precede elution',a.steps['capture1_elute'].inputs[0].material,'capture1_wash_kept')
    c('RppH followssecondelution recovery',a.steps['rpph'].inputs[0].material,'capture2_clean_kept')
    c('Control avoids capture',any(k.startswith('capture')for k in b.steps),False)
    c('Control avoids enrichedaliquotinheritance','capture_input'in b.steps,False)
    c('UnusedRNA notidealizedaway',a.terminals['pnk_input_rest'].disposition,Disposition.UNRESOLVED)
    c('Unbound fraction physicallydiscarded',a.terminals['capture1_unbound'].disposition,Disposition.DISCARD)
    c('Selected source scope satisfies publication requirements',a.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
