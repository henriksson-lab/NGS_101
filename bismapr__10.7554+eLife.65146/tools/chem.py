"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, feature, revcomp, complement_segments, oligo, panel, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SequencingPlan, SourceItem
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import NEBNEXT_HAIRPIN, NEBNEXT_HAIRPIN_MODEL, P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
from page import head, info
from seqprimers import TRUSEQ, diagram, read_spec, read_spec_table

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state, *, kind=K.MOLECULAR):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', kind, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def current_e7600_contact():
    """Vendor reference for one adapter end, without assigning the study stock."""
    adapter = NEBNEXT_HAIRPIN_MODEL
    insert = Segment('Genomic insert window', 'X' * 12, placeholder=True)
    genomic_opp = complement_segments([insert])[0]
    da = Segment('Insert 3′ dA', 'A', inferred=True)
    opposing_da = Segment('Opposing insert 3′ dA', 'A', inferred=True)
    left = Segment('E7600 5′ stem', adapter.left_stem)
    right = Segment('E7600 3′ stem', adapter.right_stem)
    dt = Segment('E7600 terminal 3′ dT', adapter.overhang_3,
                 note='Linked to the preceding base through a phosphorothioate bond.')
    view = Scene()
    view.strand('insert', (insert, da), label='Selected dA-tailed duplex')
    view.anneal('opposing insert strand', (genomic_opp, opposing_da), to='insert',
                pair=(genomic_opp.name, insert.name))
    view.anneal('hairpin 3′ stem', (right, dt), to='insert', pair=(dt.name, da.name),
                label='Current E7600 adapter paired at the compatible junction')
    view.anneal('hairpin 5′ stem', (left,), to='hairpin 3′ stem', pair=(left.name, right.name),
                mod5='P')
    view.note('hairpin 5′ stem', 'The two adapter stems belong to a single oligo. '
                                 'The distal loop includes dU and is outside this view.')
    return view


def current_e7600_abasic_reference():
    # Base removal at the current reference dU leaves the backbone continuous.
    before, _, after = NEBNEXT_HAIRPIN.partition('U')
    state = Scene()
    state.strand('reference adapter after base removal', (
        Segment('Adapter before the abasic site', before, inferred=True),
        Segment('Abasic position', '[AP]', placeholder=True, inferred=True),
        Segment('Adapter after the abasic site', after, inferred=True),
    ), label='INFERRED — current E7600 reference in sequence order', mod5='P')
    state.note('reference adapter after base removal',
               'The base is removed. The sugar-phosphate backbone is still continuous in this view.')
    return state


def render_page():
    import html
    g = protocol_graph()
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             '<h2>Sequencing readout</h2>', info(READOUT),
             read_spec_table([
                 read_spec('Read 1', 38, 'Map the genomic fragment and assign the template strand from alignment orientation', 'include'),
                 read_spec('Read 2', 38, 'Pair with Read 1 for genomic alignment', 'include'),
             ], 'The figures are instrument cycles as reported in the paper.'),
             info('Private incomplete model. ' + CAVEAT),
             panel(Scene.duplex(list(g.materials['nextseq_library'].state)).rows(),
                   caption='INFERRED — completed current E7600 family arms, with sample indexes unresolved.'),
             '<h2>From A-tailed DNA to the indexed library</h2>',
             workflow_panel(workflow_from_protocol_graph(
                 g, 'nextseq_library', stop_steps={'preligation_step'})),
             '<details><summary>Mouse runs and reference primer sites</summary>',
             info('GEO GSE160578 distinguishes the two BisMapR mESC replicates from MapR, '
                  'RNase A and RNA-seq controls. NextSeq 500 deposits SRR12959071 and SRR12959072 '
                  'have variable-length mates averaging about 37.5 bases. '
                  'The statistics do not give a fixed stored length or index-read layout.'),
             diagram(g.materials['nextseq_library'].state, (TRUSEQ['R1'], TRUSEQ['R2']),
                     caption='INFERRED — candidate Read 1 and Read 2 positions'),
             '</details>']
    for label, terminal in PREVIEWS:
        parts.extend([
            '<details><summary>' + html.escape(label) + '</summary>',
            workflow_panel(workflow_from_protocol_graph(g, terminal)), '</details>',
        ])
    parts.extend([
        '<details><summary>Current NEB E7600 adapter reference</summary>',
        info('The current E7600 manual, p. 3, prints this hairpin order. '
             'The terminal dT is compatible with the study’s dA-tailed substrate. '
             'The historical adapter order and sealed junction remain unverified.'),
        oligo('E7600 hairpin, current reference', [Segment('ordered hairpin', NEBNEXT_HAIRPIN)],
              five="5′-P-", three="-3′"),
        panel(current_e7600_contact().rows(),
              caption='INFERRED — conditional end contact for the current E7600 adapter'),
        panel(current_e7600_abasic_reference().rows(),
              caption='INFERRED — UDG leaves an abasic site in the current adapter reference'),
        info('The vendor’s USER reference includes an additional backbone-cleaving activity. '
             'The BisMapR Methods name UDG. The study’s subsequent opening step remains unassigned.'),
        '</details>',
    ])
    parts.append('</main>')
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Original precursor and kit source obligation stays uncovered','pending_originals' in g.source_coverage,False)
    c('Known end-repair catalyst has a physical catalyst port',next(p.role for p in g.steps['end_repair'].inputs if p.material=='end_repair_stock'),R.CATALYST)
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c('Every DNA molecular output continues to an operation or explicit terminal',not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    c('UDG products remain physical DNA/material rather than discarded output',all(g.materials[mid].kind is not K.WASTE for mid in g.steps['udg'].outputs))
    c('PCR directly follows UDG in source reaction envelope, before physical cleanup',g.steps['pcr'].inputs[0].material=='udg_product')
    c('Selected BisMapR frontend has no RNaseA digestion operation',not any('RNaseA' in step.label and 'WITHOUT' not in step.label and step.kind is S.DIGESTION for step in g.steps.values()))
    c.report()

def unassembled(label):
    return mixture(('source-derived DNA',(role(label),)),('possible carryover',(role('other original DNA/RNA, reaction fragments or protein carryover; quantities and exact partition unassigned'),)))

def operation(g,ident,label,kind,x,state,reagent,*,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
    stock=g.input(ident+'_stock',reagent,reagent_kind)
    out=g.product(ident+'_product',label,K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular geometry/mixture relation not computed.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(ident,label,kind,((x,R.TEMPLATE),(stock,reagent_role)),(out,),**kw)
    return out

def ligate(g,ident,label,x,adapter_label):
    adapter_scene=molecule(adapter_label,(role('source adapter; exact historical sequence/modifications and geometry unassembled'),))
    adapter=g.input(ident+'_adapter',adapter_label,K.ADAPTER,state=adapter_scene)
    enzyme=g.input(ident+'_enzyme','Enzymatics T4 DNA ligase',K.CATALYST)
    insert, _ = x.state.strands["top"].segs
    ligated = Scene.duplex([insert], label="Representative duplex interior after adapter ligation")
    ligated.note("top", "Historical adapter arms and sealed junctions lie outside this view.")
    out=g.product(ident+'_product',label,K.MOLECULAR,state=ligated)
    geometry=AdapterLigationGeometry.unavailable(
        'The source establishes the dA-tailed substrate and names E7600. The separate current-guide stem and compatible contact do not assign the historical adapter end or the sealed junction.',
        x.state, adapter_scene)
    g.react(ident,label,S.LIGATION,((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(enzyme,R.CATALYST)),(out,),geometry=geometry)
    return out

def amplify(g, x):
    source = "Published BisMapR Methods, Library preparation and sequencing"
    f = g.input('pcr_forward', 'NEB E7600 i5 primer role; exact study member unresolved',
                K.OLIGO, state=molecule('forward primer', (role('source primer identity unassembled'),)))
    r = g.input('pcr_reverse', 'NEB E7600 i7 primer role; exact study member unresolved',
                K.OLIGO, state=molecule('reverse primer', (role('source primer identity unassembled'),)))
    enzyme = g.input('pcr_enzyme', 'Q5 DNA polymerase', K.CATALYST)
    udg = g.input('udg_stock', 'Enzymatics uracil DNA glycosylase', K.CATALYST)
    mixture = g.product('pcr_mixture', 'Indexed PCR mixture containing UDG and Q5',
                        K.MOLECULAR, state=x.state)
    carried_udg = g.product('udg_in_mixture', 'UDG in the prepared PCR mixture', K.CATALYST)
    native_pcr_ports = ((f, R.STRUCTURAL), (r, R.STRUCTURAL), (enzyme, R.CATALYST))
    g.react('assemble_pcr_mixture', 'Prepare one PCR mixture with barcode primers, Q5 and UDG',
            S.GENERIC, ((x, R.TEMPLATE), (udg, R.CATALYST), *native_pcr_ports),
            (mixture, carried_udg), changes_molecule=False, source=source)
    treated = g.product('udg_product', 'Selected adapter-bearing template and uracil excision products in one PCR mixture',
                        K.MOLECULAR, state=HybridPopulation('udg', mixture.state.strands['top'].segs[0]))
    carried = tuple(
        (g.product(stock.id + '_carried', stock.label + ' carried in the same PCR mixture',
                   stock.kind, state=stock.state), port)
        for stock, port in native_pcr_ports
    )
    g.react('udg', 'Generate abasic sites in uracil-bearing DNA and adapter species within the PCR mixture',
            S.DIGESTION, ((mixture, R.TEMPLATE), (carried_udg, R.CATALYST)),
            (treated, *(stock for stock, _ in carried)), source=source,
            reason='Methods describe degradation and hairpin removal. Uracil excision itself '
                   'leaves an abasic backbone. The historical adapter design and subsequent '
                   'backbone-opening mechanism remain unassigned.')
    insert = mixture.state.strands['top'].segs[0]
    reference = Construct((
        Segment('P5', P5, inferred=True),
        Segment('Current vendor i5 interval', 'N' * 8, placeholder=True),
        Segment('Read 1 arm', TRUSEQ_READ1, inferred=True),
        insert,
        Segment('Read 2 arm complement', revcomp(TRUSEQ_READ2), inferred=True),
        Segment('Current vendor i7 interval', 'N' * 8, placeholder=True),
        Segment('P7 arm complement', revcomp(P7), inferred=True),
    ), name='INFERRED — library limited to the E7600 family reference')
    out = g.product('pcr_product', 'Source dual-indexed DNA library and remaining reaction species',
                    K.LIBRARY, state=reference, inferred=True)
    g.react('pcr', 'Amplify with the Q5 and barcode primers already present',
            S.PCR, ((treated, R.TEMPLATE), *carried), (out,),
            geometry=PCRGeometry.unavailable(treated.state, reason='The same reaction carries UDG-treated DNA, Q5 and the earlier barcode pair. '
                                            'The historical adapter arms and exact 3′ primer sites remain open.'), source=source)
    g.declare_reviewed_scope(('assemble_pcr_mixture',), source)
    return out

PAGE_FILE='bismapr.html'
TITLE='BisMapR'
NOTES='01_bismapr.html'
SOURCE = ('<a href="https://doi.org/10.7554/eLife.65146">Defining article</a>, '
          'Figure 1, Results 52–76 and Methods 142–156. '
          '<a href="https://doi.org/10.1002/cpmb.113">Cited MapR 2020 protocol</a>, '
          'chromatin release and DNA recovery.')
CAVEAT = ('BisMapR omits RNase A from the inherited MapR stop buffer. Exposed DNA and the '
          'newly synthesized strand acquire uracil by separate routes. UDG excises uracil '
          'within the PCR mixture, leaving abasic DNA. Historical adapter topology and '
          'subsequent backbone opening remain unresolved.')
READOUT = ('The NextSeq 500 ran 38 cycles for each mate. Both mates map the genomic fragment, '
           'and the alignment strand of Read 1 supplies the template-strand assignment. '
           'The paper identifies dual-index PCR and leaves index-cycle and primer contacts open.')
PREVIEWS=(("Full R-loop preparation and library recovery","nextseq_library"),)

@dataclass(frozen=True)
class HybridPopulation:
    stage: str
    retained_template: Segment | None = None
    def __post_init__(self):
        if self.stage not in {'native','cut','rna_processed','bisulfite','second_strand','udg'}:raise ValueError('unsupported selected source population')
        if self.stage == 'udg' and self.retained_template is None:
            raise ValueError('The selected UDG view needs the recovered duplex interior')
    def rows(self):
        sc=Scene()
        if self.stage != 'udg':
            sc.strand('template', [role('original hybrid-template genomic DNA; source coordinates and sequence unassigned')],
                      label='original template DNA')
        if self.stage in {'native','cut','rna_processed','bisulfite','second_strand','udg'}:
            sc.strand('displaced',[role('original displaced genomic strand; exposed cytosines selected as C-to-U class' if self.stage in {'bisulfite','second_strand'} else 'UDG-treated displaced-DNA/AP-product class; fragmented state not computed' if self.stage=='udg' else 'original displaced genomic DNA; no U label assigned')],label='displaced DNA, independent strand')
        sc.strand('rna',[role('RNA-fragment population and possible residual hybrid RNA; no physical discard' if self.stage in {'rna_processed','second_strand','udg'} else 'RNA associated noncovalently with template DNA; not a covalent DNA extension')],label='RNA or RNA-derived products')
        if self.stage in {'second_strand','udg'}:
            sc.strand('new_dna',[role('new dUTP-containing DNA second strand' if self.stage=='second_strand' else 'UDG-treated dU-DNA/AP-product class; exact secondary fragmentation unassembled')],label='new DNA, independent polymer')
        if self.stage == 'udg':
            sc.strand('selected_library_template', (
                role('adapter-derived region; opening and exact primer contact unresolved'),
                replace(self.retained_template, name='Retained hybrid-template genomic DNA'),
                role('opposite adapter-derived region; exact junction unresolved'),
            ), label='Source-selected strand carried into indexed PCR')
            sc.strand('adapter_ap', (
                role('Uracil-excision product of adapter hairpin; exact opening unassembled'),
            ), label='Uracil-targeted adapter hairpin class')
            sc.strand('free_bases', (
                role('excised uracil and other reaction products remain until actual cleanup'),
            ), label='Reaction products, separate from base calls')
        sc.strand('other',[role('other genomic DNA/protein and possible background or digestion fragments; recovery unquantified')],label='other physical material')
        return sc.rows()

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    current=g.input('cells','source mESCs,5million; native R-loop population',K.MOLECULAR,state=HybridPopulation('native'),primary=True)
    current=cleanup(g,'cell_wash','Source-cited MapR cell wash/centrifugation',current,current.state)
    mapr_wash_source = ('BisMapR Methods 144; cited MapR 2019 STAR Methods and detailed '
                        'protocol, PMC6870988 lines 162, 174–206, and MapR 2020 '
                        'methods for immobilization and targeting, PMC6986773')
    current=operation(g,'immobilize','Source-cited washed ConAbead immobilization',S.BINDING,current,current.state,'source-cited ConAbeads',reagent_kind=K.SELECTION,reagent_role=R.SELECTION)
    current=cleanup(g,'magnetic_transfer','Source-cited immobilized-cell magnetic transfer',current,current.state)
    current=operation(g,'permeabilize','Permeabilize immobilized cells in Dig-wash buffer',S.PERMEABILIZATION,current,current.state,'source-cited Dig-wash buffer')
    current=operation(g,'target','Bind the prepared RHΔ–MNase fusion to DNA:RNA hybrids',S.BINDING,current,current.state,
                      'source inactive RNase H–MNase fusion; exact hybrid occupancy open',
                      reagent_kind=K.MOLECULAR,reagent_role=R.STRUCTURAL)
    current=cleanup(g,'target_wash','Source-cited target wash before activation',current,current.state)
    targeted = g.product('targeted_cells', 'Washed targeted cell preparation', K.MOLECULAR,
                         state=current.state)
    retained = g.product('retained_fusion', 'Target-bound MNase component of the washed preparation',
                         K.CATALYST)
    g.react('target_inventory', 'Identify the nuclease retained after washing', S.GENERIC,
            ((current, R.TEMPLATE),), (targeted, retained), changes_molecule=False,
            source=mapr_wash_source)
    g.declare_reviewed_scope((
        'cell_wash_condition', 'cell_wash_step', 'immobilize_stock', 'immobilize',
        'magnetic_transfer_condition', 'magnetic_transfer_step', 'permeabilize_stock',
        'permeabilize', 'target_stock', 'target', 'target_wash_condition', 'target_wash_step',
        'target_inventory',
    ), mapr_wash_source)
    activation_source = 'BisMapR Methods 144; cited MapR 2019 STAR Methods and protocol, PMC6870988 lines 162, 208–214'
    calcium=g.input('calcium','Calcium chloride for activation of the already introduced fusion',K.CONDITION, source=activation_source)
    fragmented=g.product('mnase_product','source fusion-targeted cleavage population before physical release',K.MOLECULAR,state=HybridPopulation('cut'))
    g.react('mnase', 'Activate and digest with the retained MNase', S.DIGESTION,
            ((targeted, R.TEMPLATE), (retained, R.CATALYST), (calcium, R.CONDITION)),
            (fragmented,), source=activation_source)
    g.declare_reviewed_scope((calcium.id, 'mnase'), activation_source)
    current=fragmented
    quench = g.input('stop_release_stock', 'Modified MapR STOP buffer without RNase A',
                     K.CONDITION)
    stop_authority = ('BisMapR Methods 144 and cited MapR 2020 method, '
                      'MNase activation and chromatin release; MapR 2019 JATS lines 216–220')
    stopped = g.product('stopped_hybrids', 'Quenched cleavage mixture with hybrid RNA retained',
                        K.MOLECULAR, state=current.state)
    g.react('stop_mnase', 'Quench MNase with the BisMapR STOP mixture', S.QUENCHING,
            ((current, R.TEMPLATE), (quench, R.CONDITION)), (stopped,), source=stop_authority)
    warm = g.input('release_condition', 'Warm release interval of the cited MapR procedure',
                   K.CONDITION)
    current = g.product('stop_release_product', 'Released material and accompanying chromatin',
                        K.MOLECULAR, state=stopped.state)
    g.react('stop_release', 'Warm the stopped mixture before supernatant recovery',
            S.THERMAL_TREATMENT, ((stopped, R.TEMPLATE), (warm, R.CONDITION)),
            (current,), source=stop_authority)
    current=cleanup(g,'supernatant','Source-cited MapR release centrifugation/supernatant collection',current,current.state)
    current=operation(g,'proteolyze','Source-cited MapR SDS/proteinaseK handling; no RNaseA substitution',S.DEPROTEINIZATION,current,current.state,'source-cited ProteinaseK; exact2019/2020 quantities unresolved',reagent_kind=K.CATALYST,reagent_role=R.CATALYST)
    current=cleanup(g,'organic','Source-cited MapR DNA extraction, retaining RNA needed for hybrid protection; no perfect purity asserted',current,current.state)
    recovery_source = ('BisMapR Methods 144; cited MapR 2020 method, '
                       'chromatin release and DNA recovery, through TE resuspension; '
                       'MapR 2019 JATS lines 228–240')
    current = operation(g, 'precipitate', 'Mix the transferred aqueous phase with the precipitation stock',
                        S.GENERIC, current, current.state, 'Ammonium acetate, linear acrylamide and ethanol')
    current = cleanup(g, 'ethanol', 'Recover the precipitated nucleic acid pellet',
                      current, current.state)
    current = cleanup(g, 'pellet_wash', 'Wash the pellet and remove the wash',
                      current, current.state)
    current = operation(g, 'redissolve_pellet', 'Resuspend the recovered nucleic acids',
                        S.GENERIC, current, current.state, 'TE buffer')
    g.declare_reviewed_scope((
        'supernatant_condition', 'supernatant_step', 'proteolyze_stock', 'proteolyze',
        'organic_condition', 'organic_step', 'precipitate_stock', 'precipitate',
        'ethanol_condition', 'ethanol_step', 'pellet_wash_condition', 'pellet_wash_step',
        'redissolve_pellet_stock', 'redissolve_pellet',
    ), recovery_source)
    current=operation(g,'bisulfite','Non-denaturing EZDNA Methylation-GoldCTreagent25C3h; selected exposed C-to-U',S.CHEMICAL_CONVERSION,current,HybridPopulation('bisulfite'),'source10µlsample+10µlwater+130µlCTreagent')
    column_source = ('BisMapR Methods 144 and Zymo D5005/D5006 manufacturer guide, '
                     'pp. 8–9, column purification. Historical guide revision unassigned.')
    current = cleanup(g, 'bind_conversion_column', 'Retain the converted nucleic acids on the spin column',
                      current, current.state)
    current = cleanup(g, 'desulfonation_prewash', 'Wash the bound material before desulfonation',
                      current, current.state)
    current = operation(g, 'desulfonate', 'Desulfonate the column-bound nucleic acids',
                        S.CHEMICAL_CONVERSION, current, current.state,
                        'Zymo M-Desulphonation Buffer applied to the spin column')
    current = cleanup(g, 'desulfonation_wash', 'Use the first post-desulfonation column wash',
                      current, current.state)
    current = cleanup(g, 'desulfonation_repeat_wash', 'Use the second post-desulfonation column wash',
                      current, current.state)
    current = cleanup(g, 'desulfonation', 'Recover the desulfonated nucleic acids by column elution in 20 µL M-Elution buffer',
                      current, current.state)
    g.declare_reviewed_scope((
        'bind_conversion_column_condition', 'bind_conversion_column_step',
        'desulfonation_prewash_condition', 'desulfonation_prewash_step', 'desulfonate_stock',
        'desulfonate', 'desulfonation_wash_condition', 'desulfonation_wash_step',
        'desulfonation_repeat_wash_condition', 'desulfonation_repeat_wash_step',
        'desulfonation_condition', 'desulfonation_step',
    ), column_source)
    second_strand_source = 'BisMapR Library preparation; NEB E7550 Second Strand Module and E7760 directional kit'
    second_strand_stock = g.input(
        'second_strand_stock', 'NEB E7760 directional second-strand reaction buffer with dUTP mix',
        K.MOLECULAR, source=second_strand_source,
    )
    second_strand_buffer = g.product(
        'second_strand_buffer', 'Reaction buffer contribution in the same stock', K.CONDITION,
    )
    second_strand_nt = g.product(
        'second_strand_nt', 'dATP, dCTP, dGTP and dUTP in the same stock',
        K.MOLECULAR, source=second_strand_source,
    )
    g.react('second_strand_components', 'Identify the buffer and nucleotide contributions of one stock',
            S.GENERIC, ((second_strand_stock, R.TEMPLATE),), (second_strand_buffer, second_strand_nt),
            changes_molecule=False, source=second_strand_source)
    second_water = g.input('second_strand_water', 'Water added separately to the synthesis reaction',
                           K.CONDITION, source=g.authority)
    g.declare_reviewed_scope(('second_strand_stock', 'second_strand_components'),
                             second_strand_source)
    second_strand_enzymes = g.input(
        'second_strand_enzymes', 'NEB E7760 Second-Strand Synthesis Enzyme Mix', K.CATALYST,
    )
    second_strand = g.product(
        'second_strand_product', 'New dU-containing DNA and RNA-derived products',
        K.MOLECULAR, state=HybridPopulation('second_strand'),
    )
    g.react('second_strand', 'Second-strand synthesis in the presence of RNase H and dUTP',
            S.EXTENSION, ((current, R.TEMPLATE), (second_strand_buffer, R.CONDITION),
                          (second_strand_nt, R.STRUCTURAL), (second_water, R.CONDITION),
                          (second_strand_enzymes, R.CATALYST)), (second_strand,))
    current = second_strand
    current=cleanup(g,'second_cleanup','Source1.8xAMPure cleanup after second-strand synthesis',current,current.state)
    genomic_duplex = Construct([
        Segment('Selected converted and copied DNA duplex', 'N' * 12, placeholder=True,
                note='Schematic width; sequence and uracil positions unassigned'),
    ])
    repaired = Scene.duplex(list(genomic_duplex), label='Selected blunt end-repaired DNA')
    repair_stock = g.input(
        'end_repair_stock', 'Enzymatics End-Repair Mix; historical formulation unassigned',
        K.CATALYST,
    )
    end_repaired = g.product(
        'end_repair_product', 'Selected blunt repair product', K.MOLECULAR, state=repaired,
    )
    g.react('end_repair', 'Polish duplex ends with the Enzymatics mix', S.END_REPAIR,
            ((current, R.TEMPLATE), (repair_stock, R.CATALYST)), (end_repaired,),
            source='BisMapR Library preparation and sequencing; Enzymatics Y9140-HC-L '
                   'Rev 02 Product Description supports the blunt product class.')
    current = end_repaired
    tailed = dA_tailed_scene(EndPreparedDuplex(genomic_duplex, five_prime_phosphate=None),
                             label='Selected ligation-ready DNA after A-tailing')
    current=operation(g,'a_tail','Source Klenow exonuclease-minus A-tailing',S.TAILING,current,tailed,'source Klenow exonuclease-minus catalyst; A-tailing nucleotide stock assignment remains unassembled',reagent_kind=K.CATALYST,reagent_role=R.CATALYST)
    current=cleanup(g,'preligation','Source MinElute purification before ligation',current,current.state)
    current=ligate(g,'adapter_ligation','Source NEBE7600 Illumina adapters/T4DNA ligation',current,'source NEBE7600 adapter; historical hairpin/ends unassembled')
    size_source = 'Published BisMapR Methods, Library preparation and sequencing'
    size_beads = g.input('size_select_condition', 'AMPure XP beads', K.SELECTION,
                         source=size_source)
    size_selected = g.product(
        'size_select', 'Recovered ligated fragments selected for size >150 bp',
        K.MOLECULAR, state=current.state, source=size_source,
    )
    size_waste = g.product('size_select_waste', 'Separated size-selection discard',
                           K.WASTE, source=size_source)
    g.react('size_select_step', 'Select ligated fragments greater than 150 bp',
            S.CLEANUP, ((current, R.TEMPLATE), (size_beads, R.SELECTION)),
            (size_selected, size_waste), changes_molecule=False, source=size_source)
    g.discard(size_waste, 'The paper reports a size selection. Exact partition and recovery are unassigned.')
    current = size_selected
    current = amplify(g, current)
    current = cleanup(g, 'library', 'Source MinElute post-PCR purification', current, current.state,
                      kind=K.LIBRARY)
    run_source = 'Published BisMapR Methods, Library preparation and sequencing and Data processing'
    sequencer = g.input('nextseq', 'Illumina NextSeq 500', K.CONDITION,
                        source=run_source)
    submission = g.product('nextseq_library', 'Purified BisMapR library at acquisition',
                           K.LIBRARY, state=current.state)
    g.react('submit_library', 'Submit the purified BisMapR library for paired acquisition',
            S.GENERIC, ((current, R.TEMPLATE), (sequencer, R.CONDITION)), (submission,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((sequencer.id, 'submit_library', submission.id), run_source)
    g.sequence(submission, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 38, 'Read 2': 38},
        read_uses={'Read 1': 'Map the pair to mm10 and assign the template strand from Read 1 orientation',
                   'Read 2': 'Map the read pair to mm10 with Bowtie2'},
        limitation=READOUT,
    ))
    # Independently reviewed literal source input/operation inventory. Unknown
    # precursor-specific washes/ConA/permeabilization/recovery and kit/product
    # obligations are not declared reviewed merely because MapR was cited.
    g.declare_reviewed_scope(('cells','stop_release_stock','stop_mnase','release_condition','stop_release','bisulfite_stock','bisulfite','second_strand_water','second_strand_enzymes','second_strand','second_cleanup_condition','second_cleanup_step','end_repair_stock','end_repair','a_tail_stock','a_tail','preligation_condition','preligation_step','adapter_ligation_adapter','adapter_ligation_enzyme','adapter_ligation','size_select_condition','size_select_step','udg_stock','udg','pcr_forward','pcr_reverse','pcr_enzyme','pcr','library_condition','library_step','library'),g.authority)
    g.add_source_item(SourceItem(
        'pending_originals', 'Historical vendor documents and exact UDG, adapter and primer assembly',
        'Methods 144 cites Yan and Sarma 2020 and Yan et al. 2019 for the MapR front end. '
        'The cited protocols were compared through resuspension of the recovered material. '
        'BisMapR then enters its own bisulfite route. The later E7600 comparator leaves '
        'the historical adapter, abasic-site backbone opening and dual-index occupancy open.',
    ))
    return g
