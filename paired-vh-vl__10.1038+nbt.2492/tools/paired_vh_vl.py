"""DeKosky 2013 linkage chemistry, with source-limited sequencing handoff."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
from assembly_geometry import OverlapExtension
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp, panel, protocol_graph_panels
import seqprimers as sp
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
    DepositedReadLayout, SequencingPlan, Terminal, Disposition, MolecularRelation)
from pcr import PCRGeometry
from page import head
from protocol_views import SequencingReadout, SourceRead, assemble_page

PAGE_FILE='paired_vh_vl.html'
SOURCE=('https://doi.org/10.1038/nbt.2492; healthy-donor IgG+ repertoire Methods '
        'and cross-referenced linkage workup; published Supplementary Figure 1 and Tables 5–6')
NESTED_PCR_CYCLES = 35
MISEQ_READ_LENGTH = 250
DEPOSITED_LAYOUTS = tuple(
    DepositedReadLayout(run, (('Read 1', 251), ('Read 2', 251)),
                        f'https://www.ncbi.nlm.nih.gov/sra/{run}')
    for run in ('SRR611538', 'SRR611539')
)
H_TAIL='TATTCCCATGGCGCGCC'
L_TAIL='GGCGCGCCATGGGAATA'
PRIMER_EXAMPLES={
    'CHrev-AHX89':'CGCAGTAGCGGTAAACGGC',
    'CLrev-BRH06':'GCGGATAACAATTTCACACAGG',
    'hVH4-DP63-fwd-OE':'TATTCCCATGGCGCGCCCAGGTGCAGCTACAGCAGTGGG',
    'hVK5-fwd-OE':'GGCGCGCCATGGGAATAGCCGAAACGACACTCACGCAGTCTC',
}
NESTED={
    'hIgG-all-rev-OEnested':'ATGGGCCCTGSGATGGGCCCTTGGTGGARGC',
    'hIgM-rev-OEnested':'ATGGGCCCTGGGTTGGGGCGGATGCACTCC',
    'hIgKC-rev-OEnested':'GTGCGGCCGCAGATGGTGCAGCCACAGTTC',
    'hIgLC-rev-OEnested':'GTGCGGCCGCGAGGGYGGGAACAGAGTGAC',
}
# Bounded read check (2026-12-20): first 20,000 spots of each healthy-donor IgG+ run.
# Read starts carry hIgG-all, hIgKC and hIgLC nested primers (IgA/IgM <= 5 reads each);
# read-through shows TruSeq-type single-index adapters after an insert-terminal dA.
OBSERVED_TRUSEQ_INDEX = {'SRR611538': 'CTTGTA', 'SRR611539': 'ACTGAT'}
READ_EVIDENCE = ('SRA SRR611538/SRR611539, first 20,000 spots each: Read 1 read-through '
                 'A+GATCGGAAGAGCACACGTCTGAACTCCAGTCAC+6-nt index+ATCTCGTATGCCGTCTTCTGCTTG; '
                 'Read 2 read-through AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT')
PCR_PRIMER_EXCEPTIONS = {}

@dataclass(frozen=True)
class LinkageReference:
    """Checks the published primer-tail relation, not transcript or pairing fidelity."""
    heavy_tail: str = H_TAIL
    light_tail: str = L_TAIL

    def __post_init__(self):
        if revcomp(self.heavy_tail)!=self.light_tail:
            raise ValueError('Heavy/light primer tails must be reverse complements')

    def heavy(self):
        return Construct([
            Segment('N-terminal CH1','[constant context]',placeholder=True,inferred=True),
            Segment('VH reverse-strand region','[variable context]',placeholder=True,inferred=True),
            Segment('heavy tail complement',revcomp(self.heavy_tail),inferred=True)],name='Heavy active strand')

    def light(self):
        return Construct([
            Segment('light shared tail',self.light_tail,inferred=True),
            Segment('VL region','[variable context]',placeholder=True,inferred=True),
            Segment('N-terminal light constant region','[constant context]',placeholder=True,inferred=True)],name='Light reference strand')

    def geometry(self):
        return OverlapExtension('heavy_copy', 'light_copy', self.heavy(), self.light(), len(self.light_tail),
                                'Inferred pair with the source-known Table 5 primer tails; chain flanks schematic.')

    def product(self):
        return self.geometry().product('VH:VL linked reference (variable regions unassigned)')

    def annealed(self):
        left,right=self.heavy(),self.light()
        sc=Scene();sc.strand('heavy',list(left),label='heavy active strand')
        sc.anneal('light',complement_segments(list(right)),to='heavy',
            pair=("light shared tail'",'heavy tail complement'),label='light opposite strand')
        sc.arrow('heavy', 'Extend along the light-chain template')
        sc.note('heavy','Only the primer-derived overlap is exact; gene lengths, transcripts and amplification specificity are not modelled')
        return sc

LINK=LinkageReference()


def primer_segments(name, seq):
    """Printed primer as segments; IUPAC mixed positions stay labelled placeholders."""
    parts, run = [], ''
    for i, base in enumerate(seq):
        if base in 'ACGT':
            run += base
            continue
        if run:
            parts.append(Segment(f'{name} {len(parts) + 1}', run))
            run = ''
        parts.append(Segment(f'{name} mixed position {i + 1} ({base})', base, placeholder=True))
    if run:
        parts.append(Segment(f'{name} {len(parts) + 1}', run))
    return parts


def nested_product(linked):
    """Kappa example of the nested PCR product: primer-defined ends around the linked interval."""
    _, vh, overlap, vl, _ = linked
    return Construct([
        *primer_segments('hIgG-all-rev-OEnested', NESTED['hIgG-all-rev-OEnested']),
        Segment('IgG CH1 interval inside the nested site', '[constant context]', placeholder=True, inferred=True),
        vh, overlap, vl,
        Segment('kappa constant interval inside the nested site', '[constant context]', placeholder=True, inferred=True),
        Segment('hIgKC-rev-OEnested complement', revcomp(NESTED['hIgKC-rev-OEnested'])),
    ], name='Nested PCR product, IgG heavy and kappa light example')


def nested_pools():
    heavy = Construct(primer_segments('hIgG-all-rev-OEnested', NESTED['hIgG-all-rev-OEnested']))
    light = Scene()
    for name in ('hIgKC-rev-OEnested', 'hIgLC-rev-OEnested'):
        if light.strands:
            light.blank(next(reversed(light.strands)))
        light.strand(name, primer_segments(name, NESTED[name]), label=name)
    return heavy, light


def sequencing_library(insert):
    """INFERRED read-backed TruSeq-type single-index library around the nested product."""
    return Construct((
        Segment('P5', il.P5, 'p5', inferred=True),
        Segment('TruSeq Read 1 adapter arm', il.TRUSEQ_READ1[4:], inferred=True),
        *insert,
        Segment('insert-terminal dA', 'A', inferred=True),
        Segment('TruSeq index adapter arm', il.INDEX1_PRIMER, inferred=True),
        Segment('i7 sample index', 'N' * 6, 'cbc', placeholder=True, inferred=True,
                feature=feature('sample_index_i7', 'sample_index', 'unknown')),
        Segment('P7 reverse complement', il.P7_RC, 'p7', inferred=True),
    ), name='Read-backed healthy-donor linked-repertoire library')

def primer_pool():
    sc=Scene()
    for i,(name,seq) in enumerate(PRIMER_EXAMPLES.items()):
        sc.strand('primer'+str(i),[Segment(name,seq)],label=name)
    return sc

def protocol_graph():
    g=ProtocolGraph('Paired VH:VL — linked-repertoire branch',authority=SOURCE,representation='published_instance')
    cells=g.input('cells','Healthy-donor IgG+ B cells with the source IM-9 control in microwells',K.BIOLOGICAL,primary=True)
    lysis=g.input('lysis_buffer','LiCl/Tris +1% lithium dodecyl sulfate, EDTA and DTT; dialysis-covered wells',K.CONDITION)
    lysate=g.product('lysate','Lysed cells within sealed wells',K.MOLECULAR)
    g.react('lysis','Lyse cells under dialysis membrane',S.PERMEABILIZATION,
        ((cells,R.TEMPLATE),(lysis,R.CONDITION),(g.input('blocked_membrane','Actual prepared BSA-blocked dialysis membrane; cellulose carrier and protein blocker, not a DNA barcode',K.MOLECULAR),R.STRUCTURAL)),(lysate,))
    beads=g.input('poly_dt','Poly(dT) magnetic beads; capture in wells, recover and wash before RT-PCR',K.SELECTION)
    captured=g.product('captured','Bead-bound heavy/light mRNAs',K.MOLECULAR)
    unbound=g.product('unbound','Removed dialysis membrane and unretained lysate/wash material; RNA recovery is not perfect',K.WASTE)
    g.react('capture','Capture polyadenylated mRNA and magnetically recover/ wash beads',S.AFFINITY_CAPTURE,
        ((lysate,R.TEMPLATE),(beads,R.SELECTION)),(captured,unbound))
    g.discard(unbound,'Removed during bead recovery and washes before emulsification')
    mix=g.input('one_step_mix','Actual 2.85 ml prepared Quanta OneStep Fast RT-PCR reaction mixture with 0.05 wt% BSA and Table 5 primers; commercial-tube packaging unassigned',K.MOLECULAR)
    rt_enzyme=g.product('rt_enzyme','RT enzyme class from actual prepared reaction stock; identity/dose unassigned',K.CATALYST)
    dna_pol=g.product('linkage_polymerase','DNA polymerase class from the same actual prepared reaction stock',K.CATALYST)
    nts=g.product('linkage_nt','Nucleotides copresent in the actual prepared RT-PCR reaction stock',K.MOLECULAR)
    buffer=g.product('linkage_buffer','Actual copresent reaction-buffer class; full formulation unassembled',K.CONDITION)
    bsa=g.product('linkage_bsa','Actual 0.05 wt% BSA molecular carrier in the prepared reaction mixture',K.MOLECULAR)
    subset=Scene()
    for name in ('hVH4-DP63-fwd-OE','hVK5-fwd-OE'):
        subset.strand(name,[Segment(name,PRIMER_EXAMPLES[name])])
    primers=g.product('linkage_primers','Remaining actual Table 5 pool beyond CHrev/CLrev components; two exact representatives shown, other member classes unassembled',K.OLIGO,state=subset)
    ch=g.product('ch_amplifier','Same-pool CHrev-AHX89 component, not an extra fresh primer addition',K.OLIGO,state=Construct([Segment('CHrev-AHX89',PRIMER_EXAMPLES['CHrev-AHX89'])]))
    cl=g.product('cl_amplifier','Same-pool CLrev-BRH06 component, not an extra fresh primer addition',K.OLIGO,state=Construct([Segment('CLrev-BRH06',PRIMER_EXAMPLES['CLrev-BRH06'])]))
    g.react('one_step_inventory','Copresent components of the actual prepared RT-PCR mixture; no physical separation or duplicate primer doses',S.GENERIC,((mix,R.TEMPLATE),),(rt_enzyme,dna_pol,nts,buffer,bsa,primers,ch,cl),changes_molecule=False)
    first_view = Scene()
    for chain in ('heavy', 'light'):
        first_view.strand(chain, [Segment(chain + ' first-strand interval', '[copied receptor RNA]',
                                          placeholder=True)], label=chain + ' first-strand cDNA')
    first = g.product('first_strands', 'Heavy/light first-strand cDNA in bead-containing emulsion compartments',
                      K.MOLECULAR, state=first_view)
    g.react('rt','Reverse-transcribe heavy and light mRNA on the emulsified beads',S.REVERSE_TRANSCRIPTION,
        ((captured,R.TEMPLATE),(primers,R.STRUCTURAL),(ch,R.STRUCTURAL),(cl,R.STRUCTURAL),(rt_enzyme,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION),(bsa,R.STRUCTURAL),(g.input('emulsion_oil','Actual 9 ml mineral-oil phase with4.5% Span80/0.4% Tween80/0.05% TritonX100',K.MOLECULAR),R.STRUCTURAL),(g.input('emulsion_array','5 min low-speed agitation; 100 µl emulsion per PCR well (well count not stated)',K.CONDITION),R.CONDITION),(g.input('rt_condition','55 °C, 30 min, then 94 °C, 2 min',K.CONDITION),R.CONDITION)),(first,))
    geometry = LINK.geometry()
    heavy = g.product('heavy_copy', 'INFERRED — heavy-chain copy in the emulsion', K.MOLECULAR,
                      chemical_state=geometry.left)
    light = g.product('light_copy', 'INFERRED — light-chain copy in the same emulsion', K.MOLECULAR,
                      chemical_state=geometry.right)
    g.react('linkage_pcr', 'INFERRED — copy both chains with their Table 5 tails in the emulsion', S.PCR,
            ((first,R.TEMPLATE),(primers,R.STRUCTURAL),(ch,R.STRUCTURAL),(cl,R.STRUCTURAL),
             (dna_pol,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION)), (heavy, light),
            geometry=PCRGeometry.unavailable(first.state, reason='Table 5 V-region and constant-region primers anneal in receptor bases that differ per cell and are not drawn; only their shared overlap tails are modelled.'))
    pair = g.product('chain_pair', 'INFERRED — annealed heavy/light copies', K.MOLECULAR,
                     state=LINK.annealed(), chemical_state=geometry)
    g.react('anneal_chains', 'Pair the source-derived 3′ tails', S.HYBRIDIZATION,
            ((heavy,R.TEMPLATE),(light,R.STRUCTURAL)), (pair,))
    linked = g.product('linked', 'INFERRED — linked VH:VL class in the emulsion', K.MOLECULAR,
                       state=geometry.product('Linked VH:VL local reference'))
    byproduct = g.product('byproduct', 'Complementary-strand by-product in Supplementary Fig. 1c', K.MOLECULAR)
    g.react('extend_chains', 'Extend the paired chains in the same emulsion PCR', S.EXTENSION,
            ((pair,R.TEMPLATE),(dna_pol,R.CATALYST)), (linked, byproduct),
            geometry=geometry, relations=(MolecularRelation.OVERLAP_EXTENSION,))
    g.declare_overlap_product(linked)
    recovery_scope = {'copresent_classes': 'Linked cDNA and the Fig. 1c coproduct; individual recoveries unassigned'}
    recovery_targets = []
    inputs = ((linked, R.TEMPLATE), (byproduct, R.TEMPLATE))
    workup = (
        ('remove_bulk_oil', 'Centrifuge and remove the upper mineral oil phase',
         None, 'Emulsion after bulk oil removal', 'Upper mineral oil phase'),
        ('extract_ether_1', 'Break the emulsion with diethyl ether and remove the upper phase',
         'Diethyl ether for the first extraction', 'Aqueous cDNA fraction', 'First ether/oil upper phase'),
        ('extract_ether_2', 'Repeat the ether extraction',
         'Diethyl ether for the second extraction', 'Aqueous cDNA fraction', 'Second ether upper phase'),
        ('extract_ether_3', 'Perform the third ether extraction',
         'Diethyl ether for the third extraction', 'Aqueous cDNA fraction', 'Third ether upper phase'),
        ('evaporate_ether', 'Remove residual ether in the SpeedVac',
         None, 'Aqueous cDNA after ether removal', 'Evaporated residual ether'),
        ('bind_silica', 'Add DNA binding buffer and load the silica spin column',
         'DNA binding buffer and silica spin column', 'Column-bound cDNA', 'Column loading flow-through'),
        ('wash_silica', 'Wash the silica column twice with wash buffer',
         'Spin-column wash buffer', 'Washed column-bound cDNA', 'Combined column wash flow-through'),
        ('elute_cdna', 'Elute the recovered cDNA',
         'Nuclease-free elution water', 'Recovered cDNA mixture', 'Spent spin column'),
    )
    for key, label, supply_label, retained_label, excluded_label in workup:
        if supply_label:
            supply_key = key + '_supply'
            supply = g.input(supply_key, supply_label, K.CONDITION)
            inputs += ((supply, R.CONDITION),)
            recovery_targets.append(supply_key)
        recovered = g.product(key + '_retained', retained_label, K.MOLECULAR,
                              state=linked.state, chemical_state=recovery_scope)
        waste = g.product(key + '_excluded', excluded_label, K.WASTE)
        g.react(key, label, S.CLEANUP, inputs, (recovered, waste))
        g.discard(waste, 'Excluded by this physical workup')
        recovery_targets.extend((key, recovered.id, waste.id))
        inputs = ((recovered, R.TEMPLATE),)
    g.declare_reviewed_scope(tuple(recovery_targets), SOURCE + '; Methods line 107')
    heavy_state, light_state = nested_pools()
    heavy_nested=g.input('heavy_nested','Table 6 hIgG-all-rev-OEnested heavy constant-region primer',K.OLIGO,state=heavy_state)
    light_nested=g.input('light_nested','Table 6 hIgKC/hIgLC-rev-OEnested light constant-region primers',K.OLIGO,state=light_state)
    chosen=g.product('nested_template','cDNA aliquot selected for nested PCR',K.MOLECULAR,state=recovered.state, chemical_state=recovered.chemical_state)
    rest=g.product('recovered_stock','Nominal 36 µl remaining recovered cDNA stock',K.MOLECULAR,state=recovered.state, chemical_state=recovered.chemical_state)
    g.react('nested_input','Take a cDNA aliquot for nested PCR',S.SPLIT,((recovered,R.TEMPLATE),),(chosen,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferred recovered source cDNA stock'))
    supply=g.input('nested_supplies','Actual ThermoPol/Taq nested-PCR aggregate supplies; stock count/packaging unassigned',K.MOLECULAR)
    taq=g.product('taq','Actual Taq component from nested-PCR supplies',K.CATALYST)
    nested_nt=g.product('nested_nt','Actual nucleotide component from nested-PCR supplies; no invented dose',K.MOLECULAR)
    nested_buffer=g.product('nested_buffer','Actual ThermoPol buffer class and source 200 µl/400 nM reaction context',K.CONDITION)
    g.react('nested_inventory','Actual nested-PCR supply classes; not a master-mix packaging claim',S.GENERIC,((supply,R.TEMPLATE),),(taq,nested_nt,nested_buffer),changes_molecule=False)
    readout_source = SOURCE + '; Methods lines 121 and 125, healthy-donor nested PCR and sequencing'
    programme = g.input('nested_programme', f'{NESTED_PCR_CYCLES} nested PCR cycles in the healthy-donor workflow',
                        K.CONDITION, source=readout_source)
    g.declare_reviewed_scope((programme.id,), readout_source)
    amplified = g.product('amplified', 'Nested amplification mixture containing linked repertoire DNA',
                          K.MOLECULAR, state=nested_product(chosen.state),
                          chemical_state={'source Fig1c_coproduct': 'May persist; no sequence/yield or perfect removal assigned'})
    g.react('nested_pcr', 'Amplify the selected repertoire cDNA aliquot',
            S.PCR, ((chosen, R.TEMPLATE), (heavy_nested, R.STRUCTURAL), (light_nested, R.STRUCTURAL),
                    (taq, R.CATALYST), (nested_nt, R.STRUCTURAL), (nested_buffer, R.CONDITION),
                    (programme, R.CONDITION)), (amplified,), source=readout_source,
            geometry=PCRGeometry.unavailable(chosen.state,
                reason='The recovered linked repertoire interval enters nested PCR. The Table 6 '
                       'primers anneal in IgG CH1 and kappa/lambda constant-region bases, which '
                       'this model does not draw; the product ends are the primer sequences.'))
    gel=g.input('gel','Agarose gel electrophoresis and band extraction',K.SELECTION)
    selected=g.product('selected','Gel-selected approximately 850 bp product population; exact coproduct partition unassigned',K.MOLECULAR,state=amplified.state,chemical_state=amplified.chemical_state)
    rejected=g.product('gel_rejected','Other DNA bands and unrecovered gel material',K.WASTE)
    g.react('gel_select','Gel-purify linked-size product',S.CLEANUP,
        ((amplified,R.TEMPLATE),(gel,R.SELECTION)),(selected,rejected))
    g.discard(rejected,'Excluded by band selection; no assertion that the Fig.1c class is quantitatively removed')
    # The nested primers carry no Illumina sequence, and the article names no library kit. The
    # deposited reads (READ_EVIDENCE) show TruSeq-type single-index adapters joined to an
    # insert-terminal dA, with both chain orientations at Read 1; one orientation is drawn.
    final = sequencing_library(selected.state)
    finished=g.product('finished_repertoire','INFERRED — read-backed TruSeq-type linked-repertoire library',K.MOLECULAR,
                       state=final, chemical_state=selected.chemical_state, inferred=True)
    g.react('sequencing_handoff','Source-limited library preparation handoff',S.MAGIC,
        ((selected,R.TEMPLATE),),(finished,),
        reason='The healthy-donor Methods report MiSeq sequencing of the gel-selected linked product '
               'but name no library kit or steps. Deposited reads show TruSeq-type single-index '
               'adapters after an insert-terminal dA, so the article does not support drawing the '
               'end repair, ligation or enrichment reactions individually.', source=readout_source + '; ' + READ_EVIDENCE)
    instrument=g.input('miseq_loading_context','Illumina MiSeq paired-end acquisition',K.CONDITION)
    lib=g.product('library','Linked-repertoire library acquired on MiSeq',K.LIBRARY,
                  state=finished.state, chemical_state=finished.chemical_state)
    g.react('load_miseq','Deliver the prepared repertoire library to the MiSeq',
            S.GENERIC,((finished,R.TEMPLATE),(instrument,R.CONDITION)),(lib,),changes_molecule=False)
    g.declare_reviewed_scope((instrument.id,'load_miseq'),readout_source)
    g.sequence(lib,SequencingPlan(library=final, primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2']),
        acquired_roles=('Read 1','Read 2'),
        read_lengths={'Read 1':MISEQ_READ_LENGTH,'Read 2':MISEQ_READ_LENGTH},
        deposited_reads=DEPOSITED_LAYOUTS,
        limitation='The TruSeq-type adapters are inferred from read-through in the deposited reads; the article '
                   'names no library kit. Either chain can lie at the Read 1 end; one orientation is drawn. '
                   'The published acquisition is 2×250. The archive reports 251 bases per '
                   'mate for each healthy donor. The source does not assign the reconciliation '
                   'of those counts or the native mate-to-chain order.'))
    g.declare_reviewed_scope(('cells','lysis_buffer','lysate','lysis','poly_dt','captured','unbound','capture',
        'ch_amplifier','cl_amplifier','linkage_primers','one_step_mix','first_strands','rt','linked','byproduct','linkage_pcr','anneal_chains','extend_chains',
        'heavy_nested','light_nested','taq','amplified',
        'nested_pcr','gel','selected','gel_rejected','gel_select','library','sequencing_handoff'),SOURCE)
    g.declare_reviewed_scope(('emulsion_oil','emulsion_array','rt_condition','blocked_membrane', 'one_step_inventory', 'nested_input', 'nested_supplies', 'nested_inventory'),'Same source Methods103–107 and publishedFig1/Table 5–6: prepared blocked membrane/2.85ml RT-PCR reaction mixture withBSA andcopresent primer components,4-of40ul cDNA nested template, actual source supply classes. No extra primer doses or pure-product separation implied.')
    return g.require_publishable()

def render_page():
    g = protocol_graph()
    plan = g.sequencing['library']
    readout = SequencingReadout(
        'library',
        caption='INFERRED — selected approximately 850 bp linked product (IgG/kappa example) between read-backed TruSeq-type adapters',
        reads=tuple(
            SourceRead(role, plan.read_lengths[role],
                       'One outer region of the linked product, covering one chain’s CDR3', 'include')
            for role in plan.acquired_roles
        ),
        after_html='<p>The analysis pairs productive heavy- and light-chain assignments by '
                   'Illumina read ID.</p>',
    )
    return assemble_page(g, (
        head('Paired VH:VL'),
        '<main class="wrap" data-protocol-complete="true"><h1>Paired VH:VL</h1>',
        '<p>The healthy-donor IgG+ library physically links heavy- and light-chain cDNA '
        'from microwell-isolated B cells.</p>',
        '<p><a href="https://doi.org/10.1038/nbt.2492">DeKosky et al. (2013)</a> · '
        '<a href="01_paired_vh_vl.html">Research notes</a></p>',
        '<h2>Link the chain copies and select the repertoire library</h2>',
        protocol_graph_panels(g, first_view=(('library', 'chain_pair'),)),
        readout.render(g),
        '<details><summary>Source primer examples</summary>',
        panel(primer_pool().rows(), caption='Four published Table 5 representative oligos'),
        '</details>', '</main>',
    ))

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('Source overlap tails are complementary',revcomp(H_TAIL),L_TAIL)
    c('Linked reference retains one overlap',LINK.product().top().count(L_TAIL),1)
    c('Source coproduct remains copresent into recovery',any(i.material=='byproduct'for i in g.steps['remove_bulk_oil'].inputs),True)
    c('No imagined coproduct separation', 'byproduct'in g.terminals,False)
    c('No arbitrary library ligation inferred',g.steps['sequencing_handoff'].kind,S.MAGIC)
    from storage import sources_root
    source=sources_root()/Path(__file__).resolve().parents[1].name/'nbt.2492_41587_2013_BFnbt2492_MOESM35_ESM.pdf.txt'
    if source.exists():
        text=''.join(source.read_text().split())
        for name,seq in {**PRIMER_EXAMPLES,**NESTED}.items():c('Published primer transcription '+name,seq in text)
    else:c.skip('Primer transcription','External published supplement unavailable')
    c('CHrev is from actual prepared reaction inventory',g.producer_of('ch_amplifier').id,'one_step_inventory')
    c('CLrev is not an extra external dose',g.producer_of('cl_amplifier').id,'one_step_inventory')
    c('RT uses same-stock nucleotide class',any(i.material=='linkage_nt'for i in g.steps['rt'].inputs),True)
    c('BSA is a molecular reaction component',g.materials['linkage_bsa'].kind,K.MOLECULAR)
    c('Nested PCR uses actual4ul selected stock',g.steps['nested_pcr'].inputs[0].material,'nested_template')
    for step_name in ('linkage_pcr', 'nested_pcr'):
        step = g.steps[step_name]
        c(step_name + ' depicts the immediate precursor',
          step.geometry.template is g.materials[step.inputs[0].material].state, True)
    c('Remaining recovered stock not sequenced',g.terminals['recovered_stock'].disposition,Disposition.UNRESOLVED)
    c('Occupied receptor context defaults inferred',all(seg.inferred for seg in LINK.product()),True)
    plan = g.sequencing['library']
    c('Healthy-donor nested PCR uses its source-specific cycle count',
      '35 nested PCR cycles' in g.materials['nested_programme'].label, True)
    c('Molecular handoff retains the selected linked interval through acquisition',
      tuple(plan.library)[2:-4], tuple(g.materials['selected'].state))
    c('Archived read lengths stay separate from the reported cycle count',
      (tuple(plan.read_lengths.values()), tuple(layout.reads for layout in plan.deposited_reads)),
      ((250, 250), ((('Read 1', 251), ('Read 2', 251)),) * 2))
    c('Read-backed adapter inference remains explicit in the open readout',
      'inferred from read-through in the deposited reads' in render_page(), True)
    c('Normal publication gate',g.publication_problems(),[])
    c.report()
