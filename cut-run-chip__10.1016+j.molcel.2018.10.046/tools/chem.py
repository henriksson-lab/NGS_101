from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      panel, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SourceCoverage, SourceItem, SequencingPlan, DepositedReadLayout,
                            Terminal, Disposition, DetailView)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from illumina import TRUSEQ_READ1

PAGE_FILE = 'cut-run-chip.html'
TITLE = 'CUT&RUN.ChIP — sequential chromatin release and capture'
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,state=None,source=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state,source=source);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),source=source,**kw);self.x=y;return y
    def clean(self,key,label,extra=(),*,state=None):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR,state=state);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(extra),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self,key,label,selected,remainder):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR);r=self.g.product(key+'_remainder',remainder,K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));self.x=y;return y

KAPA_SOURCE = (
    "Associated CUT&RUN.ChIP manuscript Methods 127; Skene and Henikoff 2017 "
    "Methods, Sequencing libraries; Skene et al. 2018 steps 38–41; "
    "KAPA Hyper Prep KR0961 v5.16 pp. 2 and 10–12 "
    "(family-level geometry inferred; exact study revision and adapter unassigned)."
)


def prepared_library_end():
    d_a = Segment("fragment 3′ dA", "A", inferred=True)
    duplex_insert = Segment("symbolic paired yeast fragment", "N" * 24, placeholder=True)
    prepared = Scene()
    prepared.strand("fragment", [duplex_insert, d_a], mod5="P",
                    label="INFERRED end-prepared fragment")
    prepared.anneal("opposite strand", [duplex_insert, d_a], to="fragment",
                    pair=(duplex_insert.name, duplex_insert.name), mod5="P")
    return prepared


def reference_adapter_end():
    adapter = Scene()
    d_t = Segment("adapter 3′ dT", "T", inferred=True)
    adapter.strand("adapter end", [d_t], label="INFERRED historical TruSeq-family tip")
    return adapter


def library_geometry(prepared, adapter):
    """Project both local bonds from the selected input fragment and adapter tip."""
    duplex_insert, d_a = prepared.strands["fragment"].segs
    d_t, = adapter.strands["adapter end"].segs
    ready = deepcopy(prepared)
    contacts = []
    for strand, tip in (("fragment", "right adapter tip"), ("opposite strand", "left adapter tip")):
        recipient_base = ready.strands[strand].segs[-1]
        ready.anneal(tip, [d_t], to=strand, pair=(d_t.name, recipient_base.name),
                     label="INFERRED adapter tip only")
        recipient = ready.ligation_end(strand, recipient_base.name, kind="cohesive",
                                       polarity="3-prime", owner="substrate")
        donor = ready.ligation_end(tip, d_t.name, kind="cohesive", polarity="3-prime",
                                   owner="adapter")
        contacts.append((donor, recipient))
    ligation = AdapterLigationGeometry.known(
        "cohesive", ready, contact_pairs=tuple(contacts),
        statement="KAPA Hyper Prep v5.16 describes 3′ dA/dT cohesive pairing. The two "
                  "local contacts belong to opposite ends of this selected kit-reference "
                  "fragment. The ordered adapter and full duplex remain unassigned.")

    outer_5 = Segment('Conditional common TruSeq adapter region', TRUSEQ_READ1[:-1], inferred=True)
    outer_3 = role("downstream adapter")
    parts = [outer_5, d_t, duplex_insert, d_a, outer_3]
    joined = Scene()
    joined.strand("product strand", parts, label="INFERRED — selected TruSeq-family ligation product")
    reverse_5 = role('Unknown upstream adapter arm on the opposite strand')
    joined.anneal("opposite product strand", [reverse_5, *parts[1:]], to="product strand",
                  pair=(duplex_insert.name, duplex_insert.name),
                  unpaired=(reverse_5.name, outer_3.name))
    for strand in joined.strands:
        joined.junction(strand, d_t.name, duplex_insert.name, "Sealed adapter-to-fragment bond")
        joined.junction(strand, d_a.name, outer_3.name, "Sealed fragment-to-adapter bond")
    joined.note("product strand", "KAPA and the named TruSeq adapter family support the shown candidate "
                "arm next to the dT junction. Only the insert and the two A/T contacts specify pairing. "
                "Other fork arms and the study’s oligo orders remain open.")
    return ligation, joined


AUTHORITY='Associated author manuscript PMC6475595 Methods107–129; no final-version equivalence or inherited predecessor/vendor whole recipe.'
def protocol_graph():
    b=B('CUT&RUN.ChIP native targeted release followed by physical histone immunoprecipitation',AUTHORITY,'One actual thawed native yeast nuclei aliquot ~5e8cell equivalents; ten-aliquot nuclei factory outside selected boundary');g=b.g
    nuclei_source = 'PMC6475595 associated manuscript, CUT&RUN.ChIP Methods, line 123'
    beads = g.input('cona', 'Bio-Mag Plus concanavalin A-coated beads', K.MOLECULAR)
    binding_buffer = g.input('conabuffer', 'HEPES/KCl/CaCl₂/MnCl₂ binding buffer', K.CONDITION)
    prepared_beads = g.product('cona_equilibrated', 'ConA beads equilibrated in binding buffer',
                               K.SELECTION)
    g.react('equilibrate_cona', 'Equilibrate the ConA beads before adding them to the nuclei',
            S.GENERIC, ((beads, R.TEMPLATE), (binding_buffer, R.CONDITION)),
            (prepared_beads,), source=nuclei_source, changes_molecule=False)
    b.op('con_a', 'Bind thawed yeast nuclei to approximately 200 µL of equilibrated ConA beads',
         S.BINDING, ((prepared_beads, R.SELECTION),),
         product='ConA-bound nuclei with liquid material pending magnetic separation',
         source=nuclei_source)
    b.clean('nuclei_wash','Magnetic decant, then wash retained ConA-bound nuclei in Dig-Wash with EDTA')
    b.op('flag_ab','Source mouseantiFLAG2h–overnight4C; extracted literal1:2 00 retained, ratio unassigned',S.BINDING,(b.stock('flag_stock','ActualmouseantiFLAG antibody',K.MOLECULAR,R.STRUCTURAL),b.cond('flag_cond','DigWash+EDTA')))
    b.clean('flag_wash','2xDigWash, no EDTA from this point')
    b.op('secondary','RabbitantiMouseIgG1:1001h4C',S.BINDING,(b.stock('secondary_stock','ActualrabbitantiMouseIgG',K.MOLECULAR,R.STRUCTURAL),))
    b.clean('secondary_wash','2xDigWash')
    b.op('pamn','SourcepA-MN360ugml,1:400 descriptor1h4C',S.BINDING,(b.stock('pamn_stock','ActualpA-MN molecular fusion stock; carried catalyst',K.MOLECULAR,R.STRUCTURAL),))
    b.clean('pamn_wash','3xDigWash; resuspend1.2ml/equilibrate0C')
    nuclei = g.product('digest_nuclei', 'Nuclei retained in the washed pA-MN preparation',
                       K.MOLECULAR)
    nuclease = g.product('retained_pamn', 'Antibody-bound pA-MN carried through the washes',
                         K.CATALYST)
    g.react('digest_inventory', 'Identify the nuclease retained on the washed nuclei', S.GENERIC,
            ((b.x, R.TEMPLATE),), (nuclei, nuclease), changes_molecule=False)
    b.x = nuclei
    b.op('digest', 'Activate the retained nuclease to digest chromatin', S.DIGESTION,
         ((nuclease, R.CATALYST), b.cond('ca', '2 mM final calcium chloride, 5 min on ice')),
         product='Digested chromatin in the same nuclear preparation; cut sites and retained '
                 'material unassigned')
    b.op('stop','Add1.2ml2xSTOP and first actual referenceDNA',S.QUENCHING,(b.stock('stop_rnase','Actual50ugmlRNaseA source2xSTOP descriptor'),b.stock('stop_glycogen','Actual40ugmlglycogen source2xSTOP descriptor',K.MOLECULAR,R.STRUCTURAL),b.stock('first_reference','Actual5–50pgml mostlymononucleosome DNA from FA-crosslinked MNase Drosophila chromatin; first reference molecular stock',K.MOLECULAR,R.SPIKE_IN),b.cond('stopbuffer','Source2xSTOP150mMNaCl/20mMEDTA/4mMEGTA; descriptor concentration convention preserved')))
    g.declare_reviewed_scope((
        'source', 'cona', 'conabuffer', 'equilibrate_cona', 'con_a',
        'nuclei_wash', 'nuclei_wash_condition', 'flag_ab', 'flag_stock', 'flag_cond',
        'flag_wash', 'flag_wash_condition', 'secondary', 'secondary_stock',
        'secondary_wash', 'secondary_wash_condition', 'pamn', 'pamn_stock',
        'pamn_wash', 'pamn_wash_condition', 'digest_inventory', 'ca', 'digest',
        'stop', 'stop_rnase', 'stop_glycogen', 'first_reference', 'stopbuffer',
    ), nuclei_source)
    b.op('warm_release', 'Warm the stopped preparation before FLAG peptide addition',
         S.THERMAL_TREATMENT, (b.cond('warm_release_conditions', 'Source 37 °C incubation'),))
    b.op('release','Compete off the first antibody with FLAG peptide',S.GENERIC,
         (b.stock('flag_peptide','Actual13ugmlFLAGpeptide',K.MOLECULAR,R.STRUCTURAL),),
         product='Released chromatin and displaced antibody-associated material before magnetic separation')
    sup=g.product('released_supernatant','Actual released supernatant; referenceDNA/capture carryover unassigned',K.MOLECULAR);res=g.product('nuclear_residue','Actual retained ConA/nuclei/bead residue',K.WASTE)
    g.react('release_separate','5min13000rpm4C then remove supernatant on magnet',S.SPLIT,((b.x,R.TEMPLATE),),(sup,res));g.discard(res,'Source residue excluded from serial ChIP production')
    assay=g.product('histone_aliquot','Actual selected H3K4me3 ChIP aliquot',K.MOLECULAR);inp=g.product('input_aliquot','Actual saved input at4C',K.MOLECULAR);other=g.product('other_aliquots','Actual other ChIP aliquots including IgG; source says7–8 and lists6 targets, allocation unassembled',K.MOLECULAR)
    g.react('split_released','Split released supernatant for physical ChIPs and saved input',S.SPLIT,((sup,R.TEMPLATE),),(assay,inp,other));g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Other source ChIPs not fabricated as same vessel or included in selectedH3K4me3/input branches.'))
    b.x=assay;b.op('histone_ab','Actual H3K4me3 antibody1:100 overnight4C',S.BINDING,(b.stock('histone_stock','ActualH3K4me3 antibody',K.MOLECULAR,R.STRUCTURAL),))
    bound=g.product('histone_bound','Actual serial histone ChIP retained fraction',K.MOLECULAR);flow=g.product('histone_flow','Actual serial ChIP nonretained fraction',K.WASTE)
    g.react('histone_capture','Source20ulProteinA for rabbitpolyclonal; ProteinG mouseH3K36me3 alternative not merged',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock('histone_beads','Actual20ulProteinA Dynabeads',K.SELECTION,R.SELECTION),b.cond('histone_capture_cond','4C15min')),(bound,flow));g.discard(flow,'Actual nonretained serialChIP fraction');b.x=bound;b.clean('histone_wash','OnceWash(noDigitonin)+.05percentTween20');selected=b.x
    serial_source = "PMC6475595 associated manuscript, Methods, CUT&RUN.ChIP, line 123"
    for name,start in (('histone',selected),('input',inp)):
        b.x=start
        extra=[b.stock(name+'_pk','Actual.2mgmlProteinaseK'),b.stock(name+'_second_reference','Actual5–50pgmlS.pombe mostlymononucleosomeDNA after MNase; second reference stock',K.MOLECULAR,R.SPIKE_IN),b.cond(name+'_extraction_buffer','Source.1percentSDS/.2mgmlPK matched input; ChIP150mMNaCl/10mMEDTA/2mMEGTA')]
        if name=='histone':extra.append(b.stock('histone_extract_glycogen','Actual40ugmlglycogen extractionbuffer',K.MOLECULAR,R.STRUCTURAL))
        b.op(name+'_extract','Digest proteins in the DNA extraction mixture',S.DEPROTEINIZATION,tuple(extra),
             product='DNA-bearing mixture with proteolysis products before solvent extraction')
        b.clean(name+'_pci', 'Recover aqueous DNA after buffered 25:24:1 phenol–chloroform–isoamyl alcohol extraction')
        b.clean(name+'_chloroform', 'Re-extract the recovered aqueous phase with one volume of chloroform in a phase-lock tube')
        b.clean(name + '_ethanol', 'Precipitate recovered DNA with ethanol and collect the pellet',
                extra=(b.stock(name + '_precip_carrier', 'Fresh glycogen precipitation carrier',
                               K.MOLECULAR, R.STRUCTURAL),))
        b.clean(name + '_pellet_wash', 'Rinse the DNA pellet in 100% ethanol and remove the wash')
        b.op(name + '_elute', 'Air-dry and dissolve the washed DNA pellet in 0.1× TE',
             S.GENERIC, (b.cond(name + '_te', 'Tris–EDTA resuspension buffer'),),
             product='Recovered DNA from this branch', source=serial_source)
        g.declare_reviewed_scope((
            name + '_extract', name + '_pk', name + '_second_reference',
            name + '_extraction_buffer', name + '_pci', name + '_pci_condition',
            name + '_chloroform', name + '_chloroform_condition', name + '_ethanol',
            name + '_ethanol_condition', name + '_precip_carrier', name + '_pellet_wash',
            name + '_pellet_wash_condition', name + '_elute', name + '_te',
        ), serial_source)
        prepared = prepared_library_end()
        b.op(name+'_end_prep','INFERRED — KAPA end repair and 3′ dA tailing', S.END_REPAIR,
             (b.stock(name+'_end_prep_mix','KAPA end-preparation mix'),),
             product='Prepared DNA; representative dA-tailed duplex',state=prepared,source=KAPA_SOURCE)
        adapter = g.input(name+'_adapter', 'Historical TruSeq-family adapter end reference',
                          K.ADAPTER, state=reference_adapter_end(), source=KAPA_SOURCE, inferred=True)
        ligation, joined = library_geometry(b.x.state, adapter.state)
        b.op(name+'_adapter_ligation','INFERRED — ligate TruSeq adapters to prepared ends', S.LIGATION,
             ((adapter, R.STRUCTURAL), b.stock(name+'_ligase','KAPA adapter ligase')),
             geometry=ligation,product='Adapter-ligated DNA; local bonds at both ends shown',
             state=joined,source=KAPA_SOURCE)
        b.clean(name+'_remove_free_adapters','AMPure XP removal of unligated adapters',state=joined)
        mix = g.input(name + '_readymix', 'KAPA HiFi HotStart ReadyMix reference',
                      K.MOLECULAR, inferred=True, source=KAPA_SOURCE)
        polymerase = g.product(name + '_pol', 'Amplification polymerase in the same ReadyMix', K.CATALYST)
        nts = g.product(name + '_pcr_nts', 'DNA nucleotides in the same ReadyMix', K.MOLECULAR)
        buffer = g.product(name + '_pcr_buffer', 'Amplification buffer in the same ReadyMix', K.CONDITION)
        components_id = name + '_pcr_components'
        g.react(components_id, 'Identify the co-present ReadyMix components', S.GENERIC,
                ((mix, R.TEMPLATE),), (polymerase, nts, buffer), changes_molecule=False,
                source=KAPA_SOURCE)
        g.declare_reviewed_scope((mix.id, components_id), KAPA_SOURCE)
        retained = b.x
        common_arm, left_tip, retained_insert, right_tip, _ = retained.state.strands['product strand'].segs
        amplified_view = Scene.duplex(
            [common_arm,
             left_tip, retained_insert, right_tip,
             Segment('uncertain right library arm', 'X' * 8, placeholder=True)],
            label='INFERRED — representative amplified library')
        amplified_view.note('top', 'The represented paired insert and local adapter-tip bases '
                                   'are copied from the comparison if both junctions are '
                                   'inside the amplicon. The study primer footprints and arm '
                                   'lengths remain unassigned.')
        b.op(name+'_library_pcr','Amplify the cleaned adapter-ligated library', S.PCR,
             (b.stock(name+'_p5','Library forward primer; ordered sequence unassigned',K.OLIGO,R.STRUCTURAL),
              b.stock(name+'_p7','Library reverse primer; ordered sequence unassigned',K.OLIGO,R.STRUCTURAL),
              (polymerase, R.CATALYST), (nts, R.STRUCTURAL), (buffer, R.CONDITION)),
             geometry=PCRGeometry.unavailable(retained.state,reason='The cleaned regional attachment is known conditionally, '
                 'while the complete paired template and study-specific primer landings remain unassigned.'),
             product='Amplified library for this branch',state=amplified_view,source=KAPA_SOURCE)
        g.declare_reviewed_scope((
            name + '_end_prep_mix', name + '_end_prep', name + '_adapter',
            name + '_ligase', name + '_adapter_ligation', name + '_remove_free_adapters',
            name + '_remove_free_adapters_condition', name + '_p5', name + '_p7',
            name + '_library_pcr',
        ), KAPA_SOURCE)
        # Check a family reference without assigning a native primer or complete duplex.
        contact_template = Construct(retained.state.strands['product strand'].segs,
                                     name='Conditional TruSeq arm with both local bonds')
        contact = PCRGeometry.single_contact(
            contact_template, PCRPrimer('TruSeq reference primer', TRUSEQ_READ1),
            strand='bottom',
            statement='A TruSeq-compatible common arm supports this one conditional contact. '
                      'The study does not identify the ordered adapter arm or exact amplification primer.',
        )
        g.annotate(DetailView(retained.id, 'INFERRED — one TruSeq-family reference contact',
                              contact.statement + ' The example preserves the local bonds and paired '
                              'fragment carried through the post-ligation bead cleanup.',
                              contact.rows()))
        reference_template = Construct(
            complement_segments(contact_template.segments),
            name='Conditional opposite strand carrying a TruSeq-compatible end',
        )
        reference_extension = PrimerExtension(
            reference_template,
            Construct([Segment('TruSeq reference primer', TRUSEQ_READ1, inferred=True)]),
            len(TRUSEQ_READ1),
            'The family reference can copy the retained insert through the '
            'reference adapter arm. The study PCR primer and reciprocal end remain open.',
        )
        g.annotate(DetailView(name + '_library_pcr',
                              'INFERRED — first copy in the TruSeq comparator',
                              reference_extension.statement, state=reference_extension))
        library = g.product(name + '_library', name + ' sequencing library', K.LIBRARY, state=b.x.state)
        run_source = 'Associated CUT&RUN.ChIP Methods, PMC6475595 JATS line 127'
        sequencer = g.input(name + '_hiseq_2500', 'Illumina HiSeq 2500 at Fred Hutchinson',
                            K.CONDITION, source=run_source)
        g.react(name + '_load', 'Submit the recovered library for sequencing', S.GENERIC,
                ((b.x, R.TEMPLATE), (sequencer, R.CONDITION)), (library,),
                changes_molecule=False, source=run_source)
        g.declare_reviewed_scope((sequencer.id, name + '_load', library.id), run_source)
        deposits = ()
        deposit_context = ''
        if name == 'histone':
            deposits = (DepositedReadLayout('SRR7504519', (('Read 1', 25), ('Read 2', 25)),
                'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR7504519&rettype=full&retmode=xml'),)
            deposit_context = ' GSM3262853 matches Sth1/H3K4me3 replicate 1 and has a verified 25+25-base deposit.'
        g.sequence(library, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2'),
            read_lengths={'Read 1': 25, 'Read 2': 25},
            deposited_reads=deposits,
            limitation='The associated Methods report paired-end sequencing for 25 cycles.'
                       + deposit_context + ' Exact adapter strands, native primer contacts and '
                       'the index cycle mask remain open.',
        ))
    g.add_source_item(SourceItem('native_serial_scope','Main Methods123 native targetedMNase release followedbyphysicalhistoneChIP, with savedinput. FA applies to first referenceDNA source, not experimental yeast nuclei.','MouseantiFLAG extracted1:2 00 not silently normalized; source pAMN360ugml1:400 descriptor retained.'))
    g.cover_source_item(SourceCoverage('native_serial_scope', 'modelled', 'split_released'))
    g.declare_reviewed_scope(('warm_release', 'warm_release_conditions', 'flag_peptide',
                              'release', 'release_separate', 'split_released',
                              'histone_ab', 'histone_stock', 'histone_capture',
                              'histone_beads', 'histone_capture_cond', 'histone_wash',
                              'histone_wash_condition', 'histone_extract_glycogen'),
                             serial_source)
    g.add_source_item(SourceItem(
        'native_library_sequences', 'Study-specific TruSeq/KAPA adapter and primer assignments',
        'The associated Methods, Library preparation and sequencing, names TruSeq and KAPA. '
        'Skene et al. 2018 Steps 38–41 points to the kit instructions and describes cycling. '
        'The selected ordered oligos, occupied PCR sites and native adapter duplex remain unassigned.',
    ))
    return g


def render_page():
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import deposited_read_layouts, render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['histone_library']
    states = graph.materials
    final = states['histone_library'].state
    route = Workflow(MolecularState('Retained H3K4me3 DNA after end repair and dA tailing',
                                    tuple(states['histone_end_prep_product'].state.rows())), track_graph=False)
    route.react('Ligate both ends of a selected fragment and recover the attached class',
                states['histone_remove_free_adapters_kept'].state.rows(),
                name='Conditional TruSeq-family ligation product')
    route.react('Amplify the ligated material for paired-end sequencing', final.rows(),
                name='Conditional amplified library')
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_cut-run-chip.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', 25, 'Genomic sequence from one recovered fragment end', 'include'),
            read_spec('Read 2', 25, 'Genomic sequence from the opposite recovered fragment end', 'include'),
        ), plan.limitation),
        deposited_read_layouts(plan),
        panel(final.rows(), caption='INFERRED — regional H3K4me3 library with a candidate TruSeq arm'),
        info('The H3K4me3 ChIP and saved input produce separate libraries. Yeast fragments '
             'report occupied chromatin. The second reference DNA supplies normalization reads.'),
        info('Private schematic based on the associated author manuscript. Inferred adapter-end '
             'geometry is a kit-family reference. The cited Skene et al. 2018 protocol '
             'describes rapid library PCR and recommends paired 25-base reads. The variant '
             'reports its own PE25 run and AMPure XP adapter cleanup. The exact study '
             'PCR cycle count, TruSeq orders and primer contacts remain open.'),
        '<h2>From the selected H3K4me3 ChIP to the library</h2>',
        workflow_panel(route),
        '<details><summary>Full H3K4me3 ChIP preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'histone_library')),
        '</details>',
        '<details><summary>Separate saved-input preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'input_library')),
        '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('Serial ChIP uses actual released aliquot',g.steps['histone_ab'].inputs[0].material,'histone_aliquot');c('Input bypasses second antibody',g.steps['input_extract'].inputs[0].material,'input_aliquot');c('Nuclear residue excluded',g.terminals['nuclear_residue'].disposition,Disposition.DISCARD);c('Two physical reference additions',all(x in g.materials for x in ('first_reference','histone_second_reference','input_second_reference')),True);c('No size selection step fabricated',not any('size_selection' in x for x in g.steps),True);c('Paired 25-cycle histone acquisition',g.sequencing['histone_library'].read_lengths,{'Read 1':25,'Read 2':25})
    c('Nuclei capture receives pre-equilibrated support',
      g.steps['con_a'].inputs[1].material, 'cona_equilibrated')
    c('Primary antibody incubation uses the magnet-retained preparation',
      g.steps['flag_ab'].inputs[0].material, 'nuclei_wash_kept')
    c('Exact archived H3K4me3 library match remains separate from the input branch',
      (g.sequencing['histone_library'].deposited_reads[0].accession,
       g.sequencing['input_library'].deposited_reads), ('SRR7504519', ()))
    for name in ('histone', 'input'):
        ligation = g.steps[name+'_adapter_ligation']
        pcr = g.steps[name+'_library_pcr']
        ends = ligation.geometry.scenes[0].ligation_ends
        c(name+' adapter geometry checks both fragment and adapter ends',
          [end.owner for end in ends], ['substrate', 'adapter', 'substrate', 'adapter'])
        c(name+' PCR takes the kept adapter-cleanup fraction',pcr.inputs[0].material,name+'_remove_free_adapters_kept')
        c(name+' selected copy retains the source-family TruSeq region and the ligating dT',
          ''.join(p.top for p in g.materials[name+'_library'].state.strands['top'].segs[:2]),
          TRUSEQ_READ1)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.molcel.2018.10.046_PMC6475595.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1016/j.molcel.2018.10.046')):
        t=p.read_text();c('Original serial supernatant split','divided into 7–8 aliquots for ChIP' in t,True);c('Original no size selection','without size-selection' in t,True);c('Original literal antiFLAG preserved','1:2 00' in t,True)
    c('Privatepartial unready',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
