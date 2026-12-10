from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow, feature,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan
from page import head,info
from pcr import PCRGeometry
from seqprimers import read_spec, read_spec_table
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',K.MOLECULAR,state=state)
        g.react(key,label,kind,inputs,(y,));return y
    def clean(key,x,label):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,K.MOLECULAR,state=x.state)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def end(g,x,label):g.sequence(x,SequencingPlan(acquisition='unspecified',limitation=label))
def incomplete(g):
    g.declare_reviewed_scope(tuple(g.materials)+tuple(g.steps),SOURCE)
    g.add_source_item(SourceItem('unassembled','Unreviewed linked originals and full molecular geometry',LIMIT));return g


from dataclasses import dataclass,replace
from protocol_graph import Terminal,Disposition

def join(g,key,inputs,label,*,state=None):
    y=g.product(key+'_product',label+'; unremoved companion species remain',K.MOLECULAR,state=state)
    g.react(key,label,S.GENERIC,tuple((x,R.TEMPLATE if i==0 else R.STRUCTURAL) for i,x in enumerate(inputs)),(y,));return y

def render_page():
    graph = protocol_graph()
    start = graph.materials['round1_library_input']
    route = Workflow(MolecularState('Sampled double-stranded DNA from a completed FBF-2 comparison round',
                                    tuple(start.state.rows())), track_graph=False)
    library = graph.materials['round1_quantified_production']
    route.react('Recover a sample-barcoded library', library.state.rows(),
                name='Recovered library with a copied 20-base binding interval',
                note='The two primer-derived ends flank the retained DNA. Figure 1A assigns '
                     'a six-base sample barcode to this library class. Its order, physical '
                     'side and acquired read role remain open.')
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>SEQRS</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Sequencing output', 'unassigned',
                                   'Copied 20-base binding interval from a selected RNA molecule.', 'include'),),
                        'The reported HiSeq 2000 acquisition uses a custom primer. Counts compare '
                        'sequence composition across the C. elegans FBF-2 comparison. Figure 1B '
                        'bins captured 20-mers by sample barcode. Primer bases, cycles and '
                        'barcode placement remain open.'),
        '<h2>From sampled DNA to a barcoded library</h2>',
        workflow_panel(route),
        '<details><summary>Full selection rounds, analytical samples and library pooling</summary>',
        info(LIMIT), workflow_panel(workflow_from_protocol_graph(graph, ENDPOINT)), '</details></main>',
    ))

TITLE='SEQRS — associated-manuscript iterative RNA selection'
SOURCE='Associated accepted manuscript PMC3375920 Approach58–60,Methods132–142,Fig1caption384–390; actual chemistry supplement gated'
LIMIT='Private incomplete source graph. Associated manuscript operations explicitly version-qualified; full published equivalence and TableS1 polymers/read primer remain unreviewed. Random20nt RNA is binding analyte, six-base sample index identifies selected libraries. No predicted affinity, purity or successful retention of every RNA.'
ENDPOINT='submitted_pool'
@dataclass(frozen=True)
class RoundSample:
    completed:int=0
    polymer:str='RNA'
    def __post_init__(self):
        if type(self.completed)is not int or self.completed<0 or self.polymer not in {'RNA','DNA'}:raise ValueError('Explicit source stage and polymer required')
    def rt_copy(self):
        if self.polymer!='RNA':raise ValueError('RT copies RNA input')
        return replace(self,polymer='DNA')
    def retranscribe(self):
        if self.polymer!='DNA':raise ValueError('T7 transcription needs DNA template')
        return replace(self,completed=self.completed+1,polymer='RNA')

def primer_b_contact():
    """Regional RNA–DNA contact described by Figure 1A, with bases unresolved."""
    sc = Scene()
    sc.strand('RNA', [
        Segment('constant A region', 'X' * 20, placeholder=True),
        Segment('random RNA binding region', 'N' * 20, placeholder=True),
        Segment('constant B region', 'X' * 20, placeholder=True),
    ])
    sc.anneal('DNA primer B', [Segment('primer B footprint', 'x' * 20, placeholder=True)],
              to='RNA', pair=('primer B footprint', 'constant B region'))
    return sc


def copied_interval(*, paired=False):
    insert = Segment('Copied 20-base RNA binding interval', 'N' * 20, placeholder=True)
    parts = [Segment('Unassigned 5′ constant span', 'XXXX', placeholder=True),
             insert, Segment('Unassigned 3′ constant span', 'XXXX', placeholder=True)]
    label = 'INFERRED — representative full-length copy of the selected binding interval'
    if paired:
        return Scene.duplex(parts, label=label)
    state = Scene()
    state.strand('cDNA', parts, label=label)
    return state


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE);op,clean=operations(g)
    x=g.input('dna_template','Source dsDNA/T7 template encoding N20 between source constant regions; full promoter/strand geometry unreviewed',K.OLIGO,primary=True)
    libraries=[]
    concentration_results=[]
    for cycle in range(1,6):
        k='round'+str(cycle)
        x=op(k+'_ivt',x,'Source T7 transcription; initial input1µg dsDNA, later template allocation/workup unassembled','AmpliScribe T7-Flash; new RNA plus original DNA/reagents retained')
        if cycle==1:
            x=op(k+'_dnase',x,'Source initial-library RNase-free DNase treatment of residual template DNA; digestion is not physical removal','Source RNase-free DNase',reagent_kind=K.CATALYST,reagent_role=R.CATALYST)
            x=clean(k+'_rna_purify',x,'Source initial-library GeneJET RNA purification; physically retain RNA preparation')
        else:
            prepared=g.product(k+'_rna_prepared','Source regenerated RNA preparation for next binding; DNA/template/enzyme/remnant inventory unassembled',K.MOLECULAR)
            g.react(k+'_regeneration_workup','Unreviewed later-cycle preparation/workup after T7 regeneration',S.MAGIC,((x,R.TEMPLATE),),(prepared,),reason='Approach/Fig1 establish iterative transcription and selection, but Methods specifies DNase/GeneJET for initial input only. No identical later-round cleanup or perfect template removal inferred.');x=prepared
        protein=g.input(k+'_protein','Source prepared GST-fusion RBP on magnetic GST-agarose; selected source protein identity/occupancy unassigned',K.MOLECULAR)
        x=join(g,k+'_bind',(x,protein),'Source150ng RNA+50–100nmol fusion protein in100µL buffer/tRNA competitor/inhibitor;30min ambient')
        x=clean(k+'_wash',x,'Source magnetic block/aspirate reaction; four200µL ice-cold washes, retain resin-associated population')
        primer=g.input(k+'_rt_primer','Source TableS1 RT primer; whole polymer unreviewed',K.OLIGO)
        annealed = g.product(k + '_heat_product',
                             'Heated and cooled resin sample with a representative primer B contact',
                             K.MOLECULAR, state=primer_b_contact())
        g.react(k + '_heat', 'Prepare the primer B contact in the resin sample',
                S.HYBRIDIZATION, ((x, R.TEMPLATE), (primer, R.STRUCTURAL)), (annealed,))
        x = annealed
        aliquot = g.product(k + '_rt_input', 'Transferred RT sample with possible resin companions',
                            K.MOLECULAR, state=annealed.state)
        rest=g.product(k+'_elution_remainder','Remaining source sample/resin after RT allocation; later fate unassigned',K.MOLECULAR)
        g.react(k+'_rt_allocate','Physical5µL source sample transfer to RT, not invented clear-supernatant collection',S.SPLIT,((x,R.TEMPLATE),),(aliquot,rest));g.terminals[rest.id]=Terminal(rest.id,Disposition.UNRESOLVED,'Actual remaining preparation not forced into RT or discarded.')
        x=op(k+'_rt',aliquot,'Source ImProm-II makes new ssDNA copies; original RNA/primer/protein companions remain until later workup','ImProm-II RT system; exact whole product geometry unassembled', state=copied_interval())
        f=g.input(k+'_pcr_forward','Source PCR primer regenerating T7 promoter; full TableS1 body unreviewed',K.OLIGO)
        r=g.input(k+'_pcr_reverse','Source PCR reverse primer; full body unreviewed',K.OLIGO)
        x=join(g,k+'_pcr',(x,f,r),'Source PCR generates dsDNA templates for next selection cycle; copies distinct from original RNA/protein',
               state=copied_interval(paired=True))
        sample=g.product(k+'_library_input','Source dsDNA aliquot for this round library; amount unreviewed',K.MOLECULAR,
                         state=x.state)
        onward=g.product(k+'_continuation','Remaining source dsDNA preparation; subsequent template transfer/workup unassembled',K.MOLECULAR)
        g.react(k+'_sample','Source round sampling for sequencing versus continued selection',S.SPLIT,((x,R.TEMPLATE),),(sample,onward))
        af = g.input(k+'_adapter_forward', 'Forward member of the sequencing adapter primer pair', K.OLIGO)
        ar = g.input(k+'_adapter_reverse', 'Reverse member of the sequencing adapter primer pair', K.OLIGO)
        adapted_duplex = Scene.duplex([
            Segment('First primer-derived library end', 'XXXX...XXXX', placeholder=True),
            *sample.state.strands['top'].segs,
            Segment('Second primer-derived library end', 'XXXX...XXXX', placeholder=True),
        ], label='INFERRED — library copy of the sampled DNA interval')
        adapted_duplex.note('top', 'The six-base sample barcode lies in the added library '
                             'sequence. Its side and exact position remain open.')
        lib = g.product(k+'_library_pcr_product', 'Adapter-amplified DNA with a 6-base sample barcode',
                        K.MOLECULAR, state=adapted_duplex)
        g.react(k+'_library_pcr', 'Amplify the sampled double-stranded DNA with sequencing adapter primers',
                S.PCR, ((sample, R.TEMPLATE), (af, R.STRUCTURAL), (ar, R.STRUCTURAL)), (lib,),
                geometry=PCRGeometry.unavailable(
                    sample.state, reason='Figure 1A specifies adapter PCR and a 6-base sample barcode. '
                    'Complete primer sequences, barcode placement and sites on the sampled duplex remain unassigned.'))
        diagnostic=g.product(k+'_qc','Separate source electrophoresis purity-assay material; actual aliquot amount unreviewed',K.QC)
        kept=g.product(k+'_production','Source production library retained separately from analytical assays',K.MOLECULAR,state=lib.state)
        g.react(k+'_qc_allocate','Separate analytical electrophoresis purity assessment',S.SPLIT,((lib,R.TEMPLATE),),(kept,diagnostic));g.terminals[diagnostic.id]=Terminal(diagnostic.id,Disposition.QC,'Analytical material not automatically pooled as sequencing substrate.')
        lib=clean(k+'_library_clean',kept,'Source individual WizardSV Gel/PCRClean-Up purification')
        quantified=g.product(k+'_quantified_production','Source purified library retained separately from PicoGreen aliquot',K.MOLECULAR,state=lib.state);quantity=g.product(k+'_picogreen','Separate source PicoGreen fluorescence quantification aliquot',K.QC)
        g.react(k+'_quantify', 'Allocate analytical and production material after column purification',
                S.SPLIT, ((lib, R.TEMPLATE),), (quantified, quantity))
        dye = g.input(k+'_picogreen_reagent', 'Quant-iT PicoGreen assay reagent', K.MOLECULAR)
        measured = g.product(k+'_concentration', 'Measured DNA concentration for this library', K.CONDITION)
        sampled = g.product(k+'_assayed_dna', 'DNA and dye in the analytical sample', K.QC)
        g.react(k+'_measure_concentration', 'Measure DNA concentration for subsequent pooling',
                S.BINDING, ((quantity, R.TEMPLATE), (dye, R.STRUCTURAL)), (sampled, measured),
                changes_molecule=False, source=SOURCE)
        g.mark_terminal(Terminal(sampled.id, Disposition.QC, 'Analytical material stays separate.'))
        concentration_results.append(measured)
        libraries.append(quantified);x=onward
    g.terminals[x.id]=Terminal(x.id,Disposition.UNRESOLVED,'Remaining DNA after selected typical five-cycle workflow; further selection not assumed.')
    allocated=g.product('pool_inputs','Source barcoded production-library fractions assigned to this batch; exact round/sample membership and allocation unassembled',K.MOLECULAR)
    allocated_other=g.product('pool_inputs_other','Other allocated barcoded source-library fractions; count and round/sample identities unassigned',K.MOLECULAR)
    unallocated=g.product('unallocated_libraries','Other prepared round libraries/remainders outside this source pool; exact identities/amounts unassigned',K.MOLECULAR)
    g.react('batch_allocation','Unreviewed source round/sample-to-sequencing-batch allocation',S.MAGIC,tuple((x,R.TEMPLATE) for x in libraries),(allocated,allocated_other,unallocated),reason='Source samples multiple rounds and pools barcoded DNA, but selected main does not assign exact lane/batch membership. Do not force every prepared round into one pool.');g.terminals[unallocated.id]=Terminal(unallocated.id,Disposition.UNRESOLVED,'Unallocated library fractions retained independently; no forced discard or acquisition.')
    pooled=g.product('pool_product','Approximately equal allocated barcoded DNA libraries; actual round/sample membership unassigned',K.LIBRARY)
    g.react('pool','Source concentration-guided multiplex pooling after unresolved batch allocation',S.POOL,((allocated,R.TEMPLATE),(allocated_other,R.TEMPLATE),
            *((result,R.CONDITION) for result in concentration_results)),(pooled,))
    selected = g.product('sequencing_aliquot', 'Source 3 pmol of pooled DNA for sequencing',
                         K.LIBRARY, state=pooled.state)
    rest = g.product('untransferred_pool_stock', 'Untransferred pooled library stock',
                     K.MOLECULAR, state=pooled.state)
    g.react('allocate_sequencing_pool', 'Select the reported aliquot for HiSeq acquisition',
            S.SPLIT, ((pooled,R.TEMPLATE),), (selected, rest),
            changes_molecule=False, source=SOURCE)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                             'Untransferred pool quantity and fate remain open.'))
    instrument = g.input('hiseq_2000', 'Illumina HiSeq 2000', K.CONDITION, source=SOURCE)
    submitted = g.product('submitted_pool', 'The selected pool aliquot at sequencing', K.LIBRARY)
    g.react('submit_pool', 'Submit the selected pool for custom-primer sequencing',
            S.GENERIC, ((selected,R.TEMPLATE),(instrument,R.CONDITION)), (submitted,),
            changes_molecule=False, source=SOURCE)
    end(g,submitted,'Associated source reports HiSeq 2000 sequencing with a custom primer. Exact cycles, index members and native primer contacts remain open.')
    return incomplete(g)
def selftest():
    from checks import Check
    c=Check();g=protocol_graph();r=RoundSample().rt_copy().retranscribe()
    c('Iteration creates RNA from a new DNA intermediate',(r.polymer,r.completed),('RNA',1))
    try:RoundSample().retranscribe();bad=False
    except ValueError:bad=True
    c('Cannot treat native RNA as a T7 DNA template',bad,True)
    c('DNase remnants remain until physical purification',g.steps['round1_rna_purify'].inputs[0].material,'round1_dnase_product')
    c('RT receives actual transferred sample',g.steps['round1_rt'].inputs[0].material,'round1_rt_input')
    c('Later-round workup does not inherit initial DNase/GeneJET','round2_dnase' in g.steps or 'round2_rna_purify' in g.steps,False)
    c('Regenerated RNA reaches binding through explicit unknown workup',g.steps['round2_bind'].inputs[0].material,'round2_rna_prepared')
    c('Remaining elution sample has unresolved later fate',g.terminals['round1_elution_remainder'].disposition,Disposition.UNRESOLVED)
    c('Next round starts with continued PCR preparation',g.steps['round2_ivt'].inputs[0].material,'round1_continuation')
    c('Each pooled branch uses retained production sample',g.steps['round1_library_clean'].inputs[0].material,'round1_production')
    c('Quantification follows source individual cleanup',g.steps['round1_quantify'].inputs[0].material,'round1_library_clean_kept')
    c('Batch allocation excludes PicoGreen assay material',g.steps['batch_allocation'].inputs[0].material,'round1_quantified_production')
    c('Pool receives allocated fractions,not forced every round',g.steps['pool'].inputs[0].material,'pool_inputs')
    c('Final continuation not silently discarded',g.terminals['round5_continuation'].disposition,Disposition.UNRESOLVED)
    c('Unreviewed whole geometry prevents promotion',g.publishable,False);c.report()
