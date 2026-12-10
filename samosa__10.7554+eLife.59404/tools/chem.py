"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_model import role, molecule
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from circular import ClosedCircle
from page import head, info
from seqprimers import read_spec, read_spec_table

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.LIBRARY if template.kind is K.LIBRARY else K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    g = protocol_graph()
    chromatin = g.materials['methylation_input']
    route = Workflow(MolecularState('Soluble K562 oligonucleosomes', tuple(chromatin.state.rows())),
                     track_graph=False)
    for key, title, caption in (
        ('mark_product', 'Mark accessible adenines in chromatin',
         'EcoGII can methylate exposed adenines. The exact marked sites and occupancy vary.'),
        ('recovered_dna_for_shear', 'Recover the marked genomic DNA',
         'RNA and protein removal leave DNA carrying native and experimentally installed adenine marks.'),
        ('repair_product', 'Prepare genomic ends for the SMRTbell adapters',
         'The selected end-prepared fragment retains its genomic interior and adenine marks.'),
        ('ligated', 'Close the template with two barcoded hairpins',
         'The two hairpins carry the same sample barcode. The hairpin order at individual bases remains open.'),
        ('library', 'Recover closed templates after exonuclease treatment',
         'The illustrated closed path survives. Free adapters and linear DNA are handled by cleanup, '
         'with remaining carryover unresolved.'),
    ):
        output = g.materials[key]
        route.react(title, output.state.rows(), name=title, note=caption)
    parts = [
        head(TITLE), '<main class="wrap"><h1>SAMOSA</h1>',
        f'<p><a href="{NOTES}">Research notes</a></p>',
        '<p>The K562 library measures accessibility across individual soluble oligonucleosomes.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Sequencing output', 'Variable', 'Each polymerase pass gives native DNA bases '
                      'and interpulse timing. Repeated passes supply the circular consensus.', 'include'),
        ), 'Matching barcodes at the two hairpins assign sample identity. Consensus gives the DNA '
           'sequence. Timing measurements support estimates of methylation and nucleosome footprints.'),
        '<h2>From marked chromatin to the retained SMRTbell</h2>', workflow_panel(route),
        '<details><summary>Matched K562 archive</summary>',
        '<p>The K562 chromatin replicate 1, cell 1 archive records one variable stored '
        'read per spot for SRR13173524, with a mean length of 621 bases. This archive '
        'statistic describes the deposited records. '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4951178">GEO GSM4951178</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR13173524">SRA SRR13173524</a></p></details>',
        '<details><summary>Full K562 preparation and acquisition</summary>',
        info(READOUT), workflow_panel(workflow_from_protocol_graph(g, 'sequel_submission')), '</details>',
    ]
    for label, terminal in (
        ('Matched control without EcoGII treatment', 'nonmeth_stock'),
        ('Naked-DNA positive control after purification', 'positive_purified'),
    ):
        parts.extend([
            '<details><summary>' + label + '</summary>',
            workflow_panel(workflow_from_protocol_graph(
                g, terminal, stop_steps={'mark_allocations'}), reference=True), '</details>',
        ])
    parts.append('</main>')
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())

    x=AdenineMarks('AACA',frozenset({0}),frozenset({0,3}))
    c('Native and experimental methylation sharechemicalmark',x.physical,frozenset({0,3}))
    c('Methylation preserves DNAalphabet',x.sequence,'AACA')
    c('End repair uses damaged-DNA repair output',g.steps['repair'].inputs[0].material,'damage_repair_product')
    c('SMRTbell ligation consumes the separately annealed working stock',
      g._producer[g.steps['ligate'].inputs[1].material],'anneal_adaptor')
    c('Exonuclease reaction retains debris before cleanup',g.steps['exonuclease'].outputs,('exonuclease_product',))
    c('First physical cleanup consumes post-digestion mixture',g.steps['cleanup_one_step'].inputs[0].material,'exonuclease_product')
    c('Actual two MNase templates are allocated before separate processing',tuple(g.steps['mnase_allocations'].outputs),('mnase_first','mnase_second'))
    c('Second processed material derives from second aliquot',g.steps['other_mnase'].inputs[0].material,'mnase_second')
    c('Naked positive derives from purified nonmethylated control',g.steps['positive_allocation'].inputs[0].material,'nonmeth_purified')
    c('Positive is repurified after its own marking',g.steps['positive_digest_rna'].inputs[0].material,'positive_marked')
    c('SAM doses enter the original reaction at distinct stages',
      (g.steps['start_marking'].inputs[2].material, g.steps['mark'].inputs[1].material),
      ('sam_initial', 'sam_replenish'))
    c('Final QA allocations do not become production library',tuple(g.terminals[k].disposition for k in ('qubit_result','bioanalyzer_result')),(Disposition.QC,Disposition.QC))
    c('Secondphysicalcleanup retained',g.steps['library_step'].inputs[0].material,'cleanup_one')
    c('Soluble recovery follows the source overnight incubation',
      g.steps['soluble_separation'].inputs[0].material, 'solubilize_product')
    c('The same selected genomic interval is retained in the closed library',
      g.materials['sequel_submission'].state.genomic,
      g.materials['mark_product'].state.strands['top'].segs[0])
    c.report()
def pop(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other original DNA/RNA/protein or reaction remnants; exact partition and recovery unquantified'),)))
def op(g,key,label,kind,x,out_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,additional=()):
    reagent=g.input(key+'_stock',reagent_label,reagent_kind)
    product=g.product(key+'_product',label,K.MOLECULAR,state=out_state)
    kw={'reason':'Source operation known; exact molecular substrate/product relation and mixture fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(key,label,kind,((x,R.TEMPLATE),(reagent,reagent_role))+tuple(additional),(product,),**kw)
    return product


def pending(g,label):
    g.add_source_item(SourceItem('unreviewed_assembly',label,'Named source operations are represented; historical end/kit/primer assembly and complete original-version applicability unreviewed.'))

PAGE_FILE='samosa.html'
TITLE='SAMOSA'
NOTES='01_samosa.html'
SOURCE='Published eLife.59404 VORv2 (exact manifest-versioned original), Methods260–270; in-vitro array branch244–252 kept separate.'
READOUT = ('The Sequel II records passes through native SMRTbell molecules. The two hairpins '
           'carry the same sample barcode. Subreads supply polymerase timing, and circular consensus '
           'supplies sequence. The analysis uses timing to infer adenine methylation and nucleosome '
           'footprints. Three 30-hour movies used 2 hours of pre-extension for the first movie and '
           '0.7 hours for each later movie. Historical primer and polymerase contacts remain open.')
@dataclass(frozen=True)
class AdenineMarks:
    sequence:str
    native:frozenset[int]=frozenset()
    installed:frozenset[int]=frozenset()
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGT'):raise ValueError('explicitDNA required')
        if any(not isinstance(p,frozenset) or any(type(i)is not int or not 0<=i<len(self.sequence) or self.sequence[i]!='A' for i in p) for p in (self.native,self.installed)):raise ValueError('m6dA must occupy actual adenines')
    @property
    def physical(self):return self.native|self.installed

@dataclass(frozen=True)
class SMRTbellPreparation:
    genomic: Segment
    remainder: str

    def rows(self):
        opposite, = complement_segments([self.genomic])
        path = Construct((
            self.genomic,
            role('first hairpin, carrying the shared sample barcode'),
            opposite,
            role('opposite hairpin, carrying the same sample barcode'),
        ), name='Representative covalently closed SMRTbell')
        closed = ClosedCircle(path, path.segments[-1].name, path.segments[0].name)
        other = pop(self.remainder)
        return [*closed.rows('Closed path through both genomic strands and both hairpin adapters'),
                *other.rows()]


def marked_duplex(body, label, remainder):
    scene = Scene.duplex([body], label=label)
    scene.note('top', 'Native and installed adenine marks are at unassigned positions.')
    scene.strand('carryover', [role(remainder)], label='Possible carryover')
    return scene


def control_purification(g, prefix, source):
    rnase = g.input(prefix + '_rnase', 'Source RNase A, 10 µL', K.CATALYST)
    after_rnase = g.product(prefix + '_rnase_mixture', 'DNA and RNA digestion products', K.MOLECULAR)
    rnase_condition = g.input(prefix + '_rnase_time', '10 min at room temperature', K.CONDITION)
    g.react(prefix + '_digest_rna', 'Digest RNA before protein digestion', S.DIGESTION,
            ((source, R.TEMPLATE), (rnase, R.CATALYST), (rnase_condition, R.CONDITION)),
            (after_rnase,))
    pk = g.input(prefix + '_pk', '20 µL proteinase K, 20 mg/mL', K.CATALYST)
    sds = g.input(prefix + '_sds', '20 µL of 10% SDS, 65 °C for 2 h to overnight', K.CONDITION)
    digested = g.product(prefix + '_digested', 'DNA and proteolysis products before extraction',
                         K.MOLECULAR)
    g.react(prefix + '_deproteinize', 'Digest proteins in SDS', S.DEPROTEINIZATION,
            ((after_rnase, R.TEMPLATE), (pk, R.CATALYST), (sds, R.CONDITION)), (digested,))
    aqueous = g.product(prefix + '_aqueous', 'Retained aqueous phase', K.MOLECULAR)
    organic = g.product(prefix + '_organic', 'Nonretained organic and interface material', K.WASTE)
    solvent = g.input(prefix + '_solvent', 'Equal volume of phenol–chloroform', K.SELECTION)
    g.react(prefix + '_extract', 'Extract DNA into the aqueous phase', S.CLEANUP,
            ((digested, R.TEMPLATE), (solvent, R.SELECTION)), (aqueous, organic))
    g.discard(organic, 'Excluded at aqueous phase transfer')
    supplies = g.input(prefix + '_workup', 'Sodium acetate, GlycoBlue, ethanol and EB',
                       K.SELECTION)
    purified = g.product(prefix + '_purified', 'Source control DNA resuspended in 50 µL EB',
                         K.MOLECULAR, state=pop('control DNA with unresolved recovery and marks'))
    waste = g.product(prefix + '_waste', 'Precipitation and wash fractions', K.WASTE)
    g.react(prefix + '_purification', 'Precipitate, wash and resuspend the extracted DNA', S.CLEANUP,
            ((aqueous, R.TEMPLATE), (supplies, R.SELECTION)), (purified, waste))
    g.discard(waste, 'Excluded during DNA precipitation and washing')
    g.declare_reviewed_scope(
        tuple(prefix + suffix for suffix in (
            '_rnase', '_rnase_time', '_digest_rna', '_pk', '_sds', '_deproteinize',
            '_solvent', '_extract', '_workup', '_purification')),
        'Published eLife.59404 v2 Methods line 266, K562 sample and matched control DNA purification.')
    return purified


def control_preparations(g, chromatin):
    buffer=g.input('nonmeth_buffer','Actual source nonmethylation-control CutSmart/reaction-buffer contribution, including initialSAM; no EcoGII or replenishingSAM',K.MOLECULAR)
    nonmeth=g.product('nonmeth_reaction','Source nonmethylated-control reaction; native DNA marks unassigned, no EcoGII installation asserted',K.MOLECULAR)
    g.react('nonmeth_incubation', 'Incubate the nonmethylation control under the source '
            'reaction conditions', S.GENERIC, ((chromatin, R.TEMPLATE), (buffer, R.STRUCTURAL)),
            (nonmeth,), changes_molecule=False,
            source='Published Methods: matched control buffer without EcoGII or SAM replenishment.')
    purified=control_purification(g,'nonmeth',nonmeth)
    positive=g.product('positive_25ul','Actual25ul approximately500ng of post-purified NONmethylated control for naked-DNA positive preparation',K.MOLECULAR)
    remaining=g.product('nonmeth_stock','Nonmethylated-control material remaining after25ul selection; QA/575ng library allocation and full producer unassembled',K.MOLECULAR)
    g.react('positive_allocation','Source naked-DNA positive derives from purified nonmethylated control',S.SPLIT,((purified,R.TEMPLATE),),(positive,remaining))
    g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Source nonmethylated-control SMRTbell continuation/quantitative allocations remain unassembled.'))
    enzyme=g.input('positive_ecogii','Actual source EcoGII contribution for naked-DNA positive, as previously stated; no independent naked-DNA input invented',K.CATALYST)
    sam=g.input('positive_sam','Actual positive-control SAM/buffer supplies per referred recipe; exact allocation packaging unassembled',K.MOLECULAR)
    marked=g.product('positive_marked','Source positive EcoGII-marked naked DNA and unreacted/reagent mixture',K.MOLECULAR)
    g.react('positive_marking', 'Methylate the purified naked-DNA positive control with EcoGII',
            S.CHEMICAL_CONVERSION,
            ((positive, R.TEMPLATE), (enzyme, R.CATALYST), (sam, R.STRUCTURAL)), (marked,),
            source='Published Methods: apply the preceding EcoGII methylation procedure to '
                   'the aliquot from the purified control.')
    repurified=control_purification(g,'positive',marked)
    g.mark_terminal(Terminal(repurified.id,Disposition.UNRESOLVED,'Source positive approximately320ng SMRTbell continuation/QA/stock allocations unassembled; independent control preparation retained.'))
    g.declare_reviewed_scope(('nonmeth_buffer', 'nonmeth_incubation', 'positive_allocation',
                              'positive_ecogii', 'positive_sam', 'positive_marking'),
                             'Published eLife.59404 v2 Methods line 266, EcoGII omission from the '
                             'matched nonmethylation control and separate marking of purified control DNA.')

def recover_mnase_chromatin(g, nuclei, prefix=""):
    """Keep the two source aliquots independent through chromatin recovery."""
    source = "Published eLife.59404 VOR v2, Methods: Isolation of nuclei, MNase digest, and overnight dialysis"
    digest = prefix + "mnase"
    digested = op(g, digest, "Digest nuclear chromatin with MNase", S.DIGESTION, nuclei,
                  pop("MNase-cut chromatin, remaining DNA and cleavage remnants"),
                  "Micrococcal nuclease", K.CATALYST, R.CATALYST)
    quenched = op(g, prefix + "quench", "Quench the MNase reaction with EGTA on ice",
                  S.QUENCHING, digested, digested.state, "EGTA")
    recovered = cleanup(g, prefix + "nuclei_recovery", "Recover digested nuclei by centrifugation",
                        quenched, quenched.state)
    lysed = op(g, prefix + "solubilize", "Incubate recovered nuclei overnight in Tep20 with lysolecithin",
               S.PERMEABILIZATION, recovered,
               pop("Liberated chromatin and insoluble nuclear material"), "Tep20 and lysolecithin")
    condition = g.input(prefix + "soluble_condition", "Centrifugation to remove nuclear debris", K.CONDITION)
    soluble = g.product(prefix + "soluble", "Collected soluble chromatin supernatant", K.MOLECULAR,
                        state=pop("Soluble chromatin fibres"))
    pellet = g.product(prefix + "insoluble", "Separated insoluble pellet", K.MOLECULAR,
                       state=pop("Nuclear debris; molecular partition unassigned"))
    separation = prefix + "soluble_separation"
    g.react(separation, "Collect the soluble chromatin supernatant", S.CLEANUP,
            ((lysed, R.TEMPLATE), (condition, R.CONDITION)), (soluble, pellet),
            changes_molecule=False, source=source)
    g.mark_terminal(Terminal(pellet.id, Disposition.UNRESOLVED,
                             "Physical pellet; downstream disposition unassigned."))
    g.declare_reviewed_scope((digest + "_stock", digest, prefix + "quench_stock",
                              prefix + "quench", prefix + "nuclei_recovery_condition",
                              prefix + "nuclei_recovery_step", prefix + "solubilize_stock",
                              prefix + "solubilize", condition.id, separation), source)
    return soluble


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    x=g.input('cells','source K562 cell preparation',K.MOLECULAR,state=pop('chromatin, RNA and cellular components; methylation positions unassigned'),primary=True)
    x=cleanup(g,'cells_wash','Source300g5min/PBS wash',x,x.state)
    x=op(g,'nuclei','Source HEPES/KCl/MgCl2/Triton/glycerol nuclei isolation,5minice',S.PERMEABILIZATION,x,pop('Released nuclei and other cellular material'),'source nuclei-isolationbuffer')
    x=cleanup(g,'nuclei_wash','Source600g5min4C nuclei recovery/BufferM wash',x,x.state)
    x = op(g, "resuspend_nuclei", "Resuspend washed nuclei before allocating the two aliquots",
           S.GENERIC, x, x.state, "Prewarmed calcium-supplemented Buffer M")
    first=g.product('mnase_first','Actual first1ml nuclei aliquot for source MNase reaction',K.MOLECULAR,state=x.state)
    second=g.product('mnase_second','Actual second1ml nuclei aliquot for independently prepared source MNase reaction',K.MOLECULAR,state=x.state)
    g.react('mnase_allocations','Source262 nuclei distributed into two1ml aliquots BEFORE digestion',S.SPLIT,((x,R.TEMPLATE),),(first,second))
    isolation_source = ('Published eLife.59404 VOR v2, Methods: Isolation of nuclei, '
                        'MNase digest, and overnight dialysis, JATS line 262')
    g.declare_reviewed_scope((
        'cells', 'cells_wash_condition', 'cells_wash_step', 'nuclei_stock', 'nuclei',
        'nuclei_wash_condition', 'nuclei_wash_step', 'resuspend_nuclei_stock',
        'resuspend_nuclei', 'mnase_allocations',
    ), isolation_source)
    other_soluble = recover_mnase_chromatin(g, second, "other_")
    g.mark_terminal(Terminal(other_soluble.id, Disposition.UNRESOLVED,
                             "The source does not assign a downstream use to this separate preparation."))
    soluble = recover_mnase_chromatin(g, first)
    methylation_input=g.product('methylation_input','Actual1.5ug soluble chromatin for selected200ul methylation reaction',K.MOLECULAR,state=soluble.state)
    control_input=g.product('nonmeth_input','INFERRED matched soluble-chromatin control allocation; actual stock-sharing/mass unassembled',K.MOLECULAR,state=soluble.state,inferred=True)
    stock=g.product('soluble_stock','Untransferred soluble chromatin stock; amount/nextuse unassigned',K.MOLECULAR,state=soluble.state)
    g.react('mark_allocations','INFERRED — allocation convention: source266 methylation/control contributions; exact stock-sharing unassigned',S.SPLIT,((soluble,R.TEMPLATE),),(methylation_input,control_input,stock))
    g.mark_terminal(Terminal(stock.id,Disposition.UNRESOLVED,'No source-unsupported allocation mass or fate assigned.'))
    control_preparations(g,control_input)
    sam_initial=g.input('sam_initial','Actual initial1mM SAM molecular contribution',K.MOLECULAR)
    sam_replenish=g.input('sam_replenish','Actual SAM replenishment to6.25mM at15min; separate physical contribution',K.MOLECULAR)
    cutsmart=g.input('cutsmart','Actual1xCutSmart reaction-buffer contribution',K.CONDITION)
    ecogii = g.input('mark_stock', 'EcoGII adenine methyltransferase', K.CATALYST)
    intermediate = g.product('initial_marking', 'Chromatin and ongoing methylation mixture',
                             K.MOLECULAR, state=pop('Chromatin DNA with partially assigned adenine marks'))
    g.react('start_marking', 'Begin EcoGII methylation with the initial SAM addition',
            S.CHEMICAL_CONVERSION, ((methylation_input, R.TEMPLATE), (ecogii, R.CATALYST),
                                   (sam_initial, R.STRUCTURAL), (cutsmart, R.CONDITION)),
            (intermediate,))
    marked_body = Segment('Genomic duplex interior retaining adenine marks', 'X' * 24, placeholder=True)
    x = g.product('mark_product', 'EcoGII-treated chromatin and reaction material',
                  K.MOLECULAR, state=marked_duplex(marked_body, 'Selected marked genomic interval',
                                                  'Untargeted chromatin and marking reagents'))
    continuation = g.input('mark_continuation', 'Continue incubation at 37 °C after replenishment',
                           K.CONDITION)
    g.react('mark', 'Replenish SAM after 15 min and continue the same marking reaction',
            S.CHEMICAL_CONVERSION, ((intermediate, R.TEMPLATE), (sam_replenish, R.STRUCTURAL), (continuation, R.CONDITION)),
            (x,), reason='The intermediate retains the EcoGII and CutSmart buffer from the '
                         'initial reaction. Only the SAM replenishment is a new addition.')
    marking_source = 'Published eLife.59404 v2, SAMOSA on K562-derived oligonucleosomes'
    g.declare_reviewed_scope(
        ('mark_allocations', sam_initial.id, sam_replenish.id, cutsmart.id, ecogii.id,
         continuation.id, 'start_marking', 'mark'), marking_source)
    x=op(g,'rnase','Treat the marking mixture with RNase A',S.DIGESTION,x,
         marked_duplex(marked_body, 'Marked DNA after RNA digestion', 'Proteins, RNA cleavage products and reagents'),
         'source RNase A',K.CATALYST,R.CATALYST)
    x=op(g,'proteolyze','Source20µlPK20mg/ml+20µl10%SDS65C at least2h/overnight; peptide remnants remain',S.DEPROTEINIZATION,x,
         marked_duplex(marked_body, 'Marked DNA after protein digestion', 'Peptide fragments and reagents'),
         'source proteinaseK',K.CATALYST,R.CATALYST)
    x=cleanup(g,'organic','Source phenol:chloroform extraction/aqueous recovery',x,x.state)
    x=cleanup(g,'ethanol','Source NaOAc/GlycoBlue/3volEtOHovernight−20C;spin/70%EtOHwash/EB',x,x.state)
    dna_qc=g.product('recovered_dna_qubit','Analytical sample of purified genomic DNA for Qubit',K.QC)
    retained=g.product('recovered_dna_for_shear','Purified genomic DNA retained for shearing',
                       K.MOLECULAR,state=x.state)
    g.react('allocate_recovered_dna_qc','Sample purified genomic DNA for Qubit quantification',
            S.SPLIT,((x,R.TEMPLATE),),(dna_qc,retained),changes_molecule=False,
            source='Published eLife.59404 v2, SAMOSA on K562-derived oligonucleosomes')
    g.mark_terminal(Terminal(dna_qc.id,Disposition.QC,'Pre-shear Qubit High Sensitivity DNA assay'))
    g.declare_reviewed_scope(
        ('rnase_stock', 'rnase', 'proteolyze_stock', 'proteolyze', 'organic_condition',
         'organic_step', 'ethanol_condition', 'ethanol_step', 'allocate_recovered_dna_qc'),
        marking_source)
    x=retained
    x=op(g,'shear','Selected original G-tube3380g1min approximately10kb; variantMNase experiments omit',S.FRAGMENTATION,x,x.state,'source G-tube; no in-vitroarray0.8x substitution')
    x=cleanup(g,'concentrate','Source0.45xAMPurePB concentration',x,x.state)
    x=op(g,'damage_repair','Repair DNA damage before end preparation',S.CHEMICAL_CONVERSION,
         x,marked_duplex(marked_body, 'Marked DNA after damage repair', 'Possible repair reaction remnants'),
         'PacBio DNA damage-repair reagents',K.CATALYST,R.CATALYST)
    prepared_dna = marked_duplex(marked_body, 'End-prepared marked genomic duplex',
                                 'Other original material and end-preparation remnants')
    x=op(g,'repair','Prepare DNA ends for SMRTbell ligation',S.END_REPAIR,
         x,prepared_dna,
         'PacBio end-repair reagents',K.CATALYST,R.CATALYST)
    ds=mixture(('source SMRTbell adapter',(role('annealed hairpin adapter; exact sequence and end geometry unassigned'),)))
    adapter_source = 'Published eLife.59404 v2, SAMOSA on K562-derived oligonucleosomes'
    adapter_stock = g.input('adapter_stock', 'Source unique PacBio SMRTbell adapter, 100 µM stock',
                            K.ADAPTER)
    anneal_buffer = g.input('adapter_buffer', '10 mM Tris-HCl pH 7.5 and 100 mM NaCl',
                            K.CONDITION)
    diluted = g.product('adaptor_diluted', '20 µM adapter working preparation before annealing',
                        K.ADAPTER)
    g.react('dilute_adaptor', 'Prepare the 20 µM adapter working solution', S.GENERIC,
            ((adapter_stock, R.TEMPLATE), (anneal_buffer, R.CONDITION)), (diluted,),
            changes_molecule=False, source=adapter_source)
    anneal_condition = g.input('adapter_temperature', '85 °C for 5 min, room temperature for '
                               '30 s, then hold at 4 °C', K.CONDITION)
    donor = g.product('adaptor', 'Annealed 20 µM SMRTbell adapter working stock',
                      K.ADAPTER, state=ds)
    g.react('anneal_adaptor', 'Anneal the SMRTbell adapter working stock', S.THERMAL_TREATMENT,
            ((diluted, R.TEMPLATE), (anneal_condition, R.CONDITION)), (donor,),
            source=adapter_source)
    enzyme=g.input('ligase','Source manufacturer SMRTbell ligation reagents',K.CATALYST,
                   source=adapter_source)
    ligated=g.product('ligated','source SMRTbell-ligatedDNA preparation',K.LIBRARY,
                       state=SMRTbellPreparation(marked_body, 'possible unligated DNA, free adapters and reagents'))
    g.react('ligate','Ligate the annealed SMRTbell working stock to the end-prepared K562 DNA',
            S.LIGATION,((x,R.TEMPLATE),(donor,R.STRUCTURAL),(enzyme,R.CATALYST)),(ligated,),
            source=adapter_source, geometry=AdapterLigationGeometry.unavailable(
                'The entire recovered sample enters the reported library preparation. '
                'The annealed working stock is distinct from the DNA substrate. '
                'Its ordered stem, end chemistry and seals remain open.', x.state, donor.state))
    x=op(g,'exonuclease','Source exonuclease cleanup reaction; digestedDNA remains until bead workup',
         S.DIGESTION,ligated,SMRTbellPreparation(marked_body, 'possible residual DNA, exonuclease products and reagents'),
         'source historical exonuclease module',K.CATALYST,R.CATALYST)
    x=cleanup(g,'cleanup_one','First source0.45xAMPurePB cleanup',x,x.state)
    x=cleanup(g,'library','Second source0.45xAMPurePB cleanup;Qubit/Bioanalyzer then acquisition',
              x,SMRTbellPreparation(marked_body, 'possible surviving carryover; recovery unquantified'))
    qubit=g.product('qubit_1ul','Final-library aliquot for Qubit',K.MOLECULAR,state=x.state)
    bioanalyzer=g.product('bioanalyzer_1ul','Final-library aliquot for Bioanalyzer',K.MOLECULAR,state=x.state)
    production=g.product('production_library','Remaining source SMRTbell library for acquisition; volume/loaded fraction unassembled',K.LIBRARY,state=x.state)
    g.react('final_qa_allocations','Source270 final-library1ulQubit and1ulBioanalyzer allocations',S.SPLIT,((x,R.TEMPLATE),),(qubit,bioanalyzer,production))
    qubit_kit = g.input('qubit_kit', 'Qubit High Sensitivity DNA Assay', K.CONDITION,
                        source=adapter_source)
    chip = g.input('bioanalyzer_chip', 'Agilent Bioanalyzer DNA chip', K.CONDITION,
                   source=adapter_source)
    concentration = g.product('qubit_result', 'Measured SMRTbell library concentration', K.QC)
    size_profile = g.product('bioanalyzer_result', 'SMRTbell library size profile', K.QC)
    g.react('measure_qubit', 'Measure library concentration by Qubit',
            S.GENERIC, ((qubit, R.ANALYTE), (qubit_kit, R.CONDITION)), (concentration,),
            changes_molecule=False, source=adapter_source)
    g.react('measure_size_profile', 'Check the library size distribution on the Bioanalyzer',
            S.GENERIC, ((bioanalyzer, R.ANALYTE), (chip, R.CONDITION)), (size_profile,),
            changes_molecule=False, source=adapter_source)
    g.mark_terminal(Terminal(concentration.id, Disposition.QC, 'Separate analytical result.'))
    g.mark_terminal(Terminal(size_profile.id, Disposition.QC, 'Separate analytical result.'))
    g.declare_reviewed_scope((
        'shear_stock', 'shear', 'concentrate_condition', 'concentrate_step',
        'damage_repair_stock', 'damage_repair', 'repair_stock', 'repair',
        'adapter_stock', 'adapter_buffer', 'dilute_adaptor', 'adapter_temperature',
        'anneal_adaptor', 'ligase', 'ligate', 'exonuclease_stock', 'exonuclease',
        'cleanup_one_condition', 'cleanup_one_step', 'library_condition', 'library_step',
    ), adapter_source)
    g.declare_reviewed_scope(('final_qa_allocations', production.id, qubit_kit.id, chip.id,
                             'measure_qubit', 'measure_size_profile'), adapter_source)
    instrument = g.input('sequel_ii_flowcell', 'Sequel II flow cells at UC Berkeley QB3 Genomics Core',
                         K.CONDITION, source=adapter_source)
    submitted = g.product('sequel_submission', 'Native SMRTbell library at Sequel II acquisition',
                          K.LIBRARY, state=production.state)
    g.react('submit_sequel_library', 'Send the retained native library to Sequel II acquisition',
            S.GENERIC, ((production, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=adapter_source)
    g.declare_reviewed_scope((instrument.id, 'submit_sequel_library', submitted.id), adapter_source)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('SMRT polymerase read',),
        read_uses={'SMRT polymerase read': 'Demultiplex by matching end barcodes, derive circular '
                    'consensus sequence and summarize interpulse timing from subreads.'},
        limitation=READOUT,
    ))
    pending(g, 'Historical PacBio kit, end repair and exonuclease originals. Published '
            'in vivo Methods (PMC7735760 line 270) specifies a separate annealed adapter '
            'working stock for the whole cleaned DNA allocation. Published Sequencing data '
            'processing, VOR v2 line 286, establishes barcode symmetry in the genomic libraries. '
            'The selected barcode sequence, hairpin order and occupied contacts remain unresolved. '
            'The in vitro array and naked-DNA continuation in line 254 is a distinct preparation.')
    return g
