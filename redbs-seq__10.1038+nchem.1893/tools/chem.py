"""Study RRredBS and matchedBS arms; source5fC→5hmC→CMS remains physical."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import Construct,Scene,Segment
from protocol_graph import ProtocolGraph,InputRole as R,MaterialKind as K,StepKind as S,SequencingPlan,Disposition,Terminal
from pcr import PCRGeometry
from protocol_model import Drawing,role
from restriction import Digest,MSPI
import seqprimers as sp
PAGE_FILE='redbs-seq.html';TITLE='redBS-seq — genomic5fC reduction with matchedBS comparator';NOTES='01_redbs-seq.html'
SOURCE='<a href="https://doi.org/10.1038/nchem.1893">Booth et al. (2014)</a>, associated manuscript PMC4188980 and published supplementary Methods, pp. 2–5. MspI cleavage from the <a href="https://www.neb.com/en/products/r0106-mspi">enzyme specification</a>.'
SUMMARY='MspI/TruSeq libraries undergo NaBH4 reduction or remain untreated, then bisulfite and KAPA Uracil+ PCR. 5fC becomes 5hmC then CMS in redBS, and U in ordinary BS; the difference in C readout estimates 5fC.'
CAVEAT='Each path represents one independently prepared genomic library. The study repeated each path in four preparations and prepared four further oxBS libraries. The diagram shows local MspI ends and idealized base-class transformations. The historical TruSeq end processing and exact genomic adapters and primers remain open.'
INITIAL=('C','5mC','5hmC','5fC')
@dataclass(frozen=True)
class RedState:
 stage:str
 carryover:str=''
 def __post_init__(self):
  if self.stage not in {'input','reduced','red_bisulfite','bs_bisulfite'}:raise ValueError('unknownredBSchemicalstage')
 def rows(self):
  values={'input':INITIAL,'reduced':('C','5mC','5hmC','5hmC'),'red_bisulfite':('U','5mC','CMS','CMS'),'bs_bisulfite':('U','5mC','CMS','U')}[self.stage]
  sc=Scene()
  for n,(old,new) in enumerate(zip(INITIAL,values)):
   sc.strand(str(n),[role('genomicflank'),Segment('physicalbase '+new,'U' if new=='U' else 'C'),role('genomicflank')],label=old+' startingbaseclass')
   sc.note(str(n),'Physicalproduct:'+new+(';reported'+('T' if new=='U' else 'C') if 'bisulfite' in self.stage else '')+';source idealizedpath,notquantitativeyield')
  if self.carryover:sc.note('0','Separatepreparationcomponents:'+self.carryover+';notcovalentlypartofDNA.')
  return sc.rows()
FINAL_LIBRARY=Construct((role('unassembledgenomicTruSeqend'),role('genome-derivedPCRsequence;redBS/BSreadoutmappingabove'),role('unassembledoppositeTruSeqend')),name='redBS/BSgenomiclibraryroles')
FINAL_CAPTION='Source-positive genomiclibraryroles;historicaladapter/indexmembersandfullstrandassemblyunassigned.'
SEQ_PRIMERS=();SEQUENCING_UNAVAILABLE='Source: HiSeq 2000, single-end 100 bases. Exact run primers, index mask and study adapter members remain unassigned.'
SEQUENCING_ENDING='Compare C fractions between redBS and BS at matched genomic positions. Incomplete conversion and background require source controls; a C call does not uniquely identify 5fC.'
READ_SPECS=(sp.read_spec('Read 1',100,'bisulfite-derivedgenomicsequence;CMS/5mCreadC,UreadT','include'),)
def digest_views():
    """Represent a local cut through one MspI site without assigning a genomic coordinate."""
    restriction = Digest(MSPI, 'N', 'N')
    intact = Scene.duplex([Segment('Left flank', 'N', placeholder=True),
                           Segment('MspI recognition site', restriction.enzyme.site),
                           Segment('Right flank', 'N', placeholder=True)],
                          on='MspI recognition site')
    left = Scene()
    left.strand('left top', [Segment('Left flank', 'N', placeholder=True),
                             Segment('Left paired end', restriction.left_top[-1])])
    left.anneal('left bottom',
                [Segment('5′ overhang', MSPI.overhang), Segment('Paired base', restriction.left_bottom_drawn[1]),
                 Segment('Left flank complement', 'N', placeholder=True)],
                to='left top', pair=('Paired base', 'Left paired end'), mod5='P')
    right = Scene()
    right.strand('right top',
                 [Segment('5′ overhang', MSPI.overhang),
                  Segment('Right paired end', restriction.right_top[-2]),
                  Segment('Right flank', 'N', placeholder=True)], mod5='P')
    right.anneal('right bottom',
                 [Segment('Right flank complement', 'N', placeholder=True),
                  Segment('Paired base', restriction.right_bottom_drawn[0])],
                 to='right top', pair=('Paired base', 'Right paired end'))
    return intact, Drawing(tuple(left.rows()) + tuple(right.rows()))


def spike_in_view():
    """Draw a printed interval of one member of the six-control stock."""
    control = Scene()
    control.strand('DNA-1', [
        role('rest of DNA-1'),
        Segment('DNA-1 Table 3 interval', 'GATGTGATGGGT'),
        role('rest of DNA-1'),
    ], label='DNA-1 control strand window')
    return control


def protocol_graph():
    g = ProtocolGraph(TITLE, authority='Booth 2014 published supplementary Methods, genomic RRBS arms')
    intact, cut_view = digest_views()
    enzyme = g.input('mspi', 'MspI reagent stock, sampled independently for each library', K.CATALYST)
    independent_preparation = (
        'dna', 'cut', 'digest', 'edta', 'stopped', 'stop_digest',
        'digest_cleanup', 'digest_cleanup_condition', 'digest_cleanup_dna', 'digest_cleanup_waste',
        'controls', 'spike_in', 'spiked_digest', 'truseq', 'adapter', 'library_prep',
        'prepared', 'truseq_cleanup',
        'truseq_cleanup_condition', 'truseq_cleanup_dna', 'truseq_cleanup_waste',
        'bisulfite_mix', 'protect_buffer', 'thermal', 'converted', 'bisulfite', 'workup',
        'workup_condition', 'workup_dna', 'workup_waste', 'pcr_template', 'workup_stock',
        'pcr_allocate', 'kapa_mix', 'primer_mix', 'kapa_inventory', 'primer_inventory',
        'polymerase', 'dntps',
        'mix_buffer', 'forward', 'reverse', 'water', 'amplified', 'pcr',
        'final', 'final_condition', 'final_dna', 'final_waste', 'qc_allocate',
        'qubit', 'tapestation', 'sequencing_library',
    )

    for prefix, arm in (('red', 'redBS'), ('bs', 'Untreated BS')):
        def stock(key, label, kind=K.CONDITION, **kwargs):
            return g.input(f'{prefix}_{key}', label, kind, **kwargs)

        def product(key, label, kind=K.MOLECULAR, **kwargs):
            return g.product(f'{prefix}_{key}', label, kind, **kwargs)

        def react(key, label, kind, inputs, outputs, **kwargs):
            return g.react(f'{prefix}_{key}', label, kind, inputs, outputs, **kwargs)

        def clean(key, template, label, *, state=None, kind=K.MOLECULAR):
            selection = stock(key + '_condition', label, K.SELECTION)
            recovered = product(key + '_dna', f'{arm} recovered DNA', kind,
                                state=template.state if state is None else state)
            waste = product(key + '_waste', 'Material removed during cleanup', K.WASTE)
            react(key, label, S.CLEANUP, ((template, R.TEMPLATE), (selection, R.SELECTION)),
                  (recovered, waste))
            g.discard(waste, 'Removed by the source cleanup operation.')
            return recovered

        dna = stock('dna', f'{arm} independent 1 µg mouse ES-cell DNA preparation',
                    K.MOLECULAR, primary=True, state=intact)
        cut = product('cut', 'Restriction fragments with 5′ CG overhangs', state=cut_view)
        react('digest', f'{arm} MspI digest', S.DIGESTION,
              ((dna, R.TEMPLATE), (enzyme, R.CATALYST)), (cut,))
        edta = stock('edta', 'EDTA quench solution')
        stopped = product('stopped', 'Quenched digest mixture', state=cut_view)
        react('stop_digest', 'Quench the digest with EDTA', S.QUENCHING,
              ((cut, R.TEMPLATE), (edta, R.CONDITION)), (stopped,))
        current = clean('digest_cleanup', stopped, 'GeneJET purification and EB elution')
        control_view = spike_in_view()
        control = stock('controls', 'Synthetic control DNA spike-ins', K.MOLECULAR,
                        state=control_view)
        mixed = product('spiked_digest', 'Recovered genomic digest with separate control DNA',
                        state=Drawing(tuple(cut_view.rows()) + tuple(control_view.rows())))
        react('spike_in', 'Add the six-control DNA stock to the recovered digest',
              S.GENERIC, ((current, R.TEMPLATE), (control, R.SPIKE_IN)), (mixed,),
              changes_molecule=False)
        kit = stock('truseq', 'Historical TruSeq library preparation reagents')
        adapter = stock('adapter', 'Study TruSeq adapter stock diluted 1:10', K.ADAPTER)
        prepared = product('prepared', f'{arm} independently prepared adapter-bearing DNA',
                           state=RedState('input'))
        react('library_prep', 'Prepare one adapter-bearing library from the spiked digest',
              S.MAGIC, ((mixed, R.TEMPLATE), (kit, R.CONDITION),
                        (adapter, R.STRUCTURAL)), (prepared,),
              reason='The historical TruSeq revision and exact end processing, adapter members and junctions remain unassigned.')
        current = clean('truseq_cleanup', prepared, 'Final TruSeq AMPure purification and water elution')

        chemical = 'bs_bisulfite'
        if prefix == 'red':
            bh4 = stock('borohydride', 'Fresh sodium borohydride', K.MOLECULAR)
            reduction = stock('reduction_condition', 'Aqueous reduction at room temperature in the dark')
            reduced = product('reduced', '5fC reduced to 5hmC',
                              state=RedState('reduced', 'Reduction mixture'))
            react('reduce', 'Reduce 5fC to 5hmC with NaBH4', S.CHEMICAL_CONVERSION,
                  ((current, R.TEMPLATE), (bh4, R.STRUCTURAL), (reduction, R.CONDITION)), (reduced,))
            acetate = stock('acetate', 'Sodium acetate in the quench solution', K.MOLECULAR)
            quench = stock('quench_condition', 'Acetate quench at pH 5 with gas evolution')
            current = product('quenched', 'Reduced DNA in the quenched aqueous mixture',
                              state=RedState('reduced', 'Remaining aqueous components'))
            react('quench_reduction', 'Quench the reduction', S.QUENCHING,
                  ((reduced, R.TEMPLATE), (acetate, R.STRUCTURAL), (quench, R.CONDITION)), (current,))
            chemical = 'red_bisulfite'

        bisulfite = stock('bisulfite_mix', 'EpiTect bisulfite mix', K.MOLECULAR)
        protect = stock('protect_buffer', 'EpiTect DNA Protect Buffer')
        thermal = stock('thermal', 'Two FFPE thermal cycles')
        converted = product('converted', f'{arm} bisulfite-conversion products',
                            state=RedState(chemical, 'Bisulfite mix before FFPE workup'))
        react('bisulfite', f'{arm} bisulfite conversion', S.CHEMICAL_CONVERSION,
              ((current, R.TEMPLATE), (bisulfite, R.STRUCTURAL),
               (protect, R.CONDITION), (thermal, R.CONDITION)), (converted,))
        purified = clean('workup', converted, 'EpiTect FFPE workup', state=RedState(chemical))
        template = product('pcr_template', '10 µL bisulfite-treated DNA allocated to PCR',
                           state=purified.state)
        remainder = product('workup_stock', 'Unassigned remainder of recovered DNA, if any',
                            state=purified.state)
        react('pcr_allocate', 'Allocate purified DNA to library PCR', S.SPLIT,
              ((purified, R.TEMPLATE),), (template, remainder))
        g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'The original does not assign remaining volume or fate.'))

        master_mix = stock('kapa_mix', '25 µL prepared 2× KAPA HiFi Uracil+ master mix', K.MOLECULAR)
        primer_mix = stock('primer_mix', '5 µL Illumina primer mix, 10 µM each', K.MOLECULAR)
        polymerase = product('polymerase', 'KAPA HiFi Uracil+ polymerase in master mix', K.CATALYST)
        dntps = product('dntps', 'Nucleotide contribution from master mix')
        buffer = product('mix_buffer', 'Master-mix buffer components', K.CONDITION)
        forward = product('forward', 'TruSeq forward primer in mix; exact member unresolved', K.OLIGO)
        reverse = product('reverse', 'TruSeq reverse primer in mix; exact member unresolved', K.OLIGO)
        react('kapa_inventory', 'Identify the KAPA master-mix contributions', S.GENERIC,
              ((master_mix, R.TEMPLATE),), (polymerase, dntps, buffer),
              changes_molecule=False)
        react('primer_inventory', 'Identify the Illumina primer-mix contributions', S.GENERIC,
              ((primer_mix, R.TEMPLATE),), (forward, reverse), changes_molecule=False)
        water = stock('water', '10 µL PCR water')
        amplicons = product('amplified', f'Amplified {arm} library', state=FINAL_LIBRARY)
        react('pcr', f'Amplify {arm} library with KAPA HiFi Uracil+, 12 cycles', S.PCR,
              ((template, R.TEMPLATE), (polymerase, R.CATALYST), (dntps, R.STRUCTURAL),
               (buffer, R.CONDITION), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
               (water, R.CONDITION)), (amplicons,),
              geometry=PCRGeometry.unavailable(template.state,
                reason='The historical genomic TruSeq primer members and full binding geometry remain unassigned.'))
        library = clean('final', amplicons, 'Purify library with AMPure XP',
                        state=amplicons.state, kind=K.LIBRARY)
        qubit = product('qubit', 'Qubit concentration-measurement aliquot', K.QC, state=library.state)
        tape = product('tapestation', 'TapeStation size-measurement aliquot', K.QC, state=library.state)
        sequencing = product('sequencing_library', f'{arm} library for single-end sequencing',
                             K.LIBRARY, state=library.state)
        react('qc_allocate', 'Allocate final library to QC and sequencing', S.SPLIT,
              ((library, R.TEMPLATE),), (qubit, tape, sequencing))
        g.mark_terminal(Terminal(qubit.id, Disposition.QC, 'Qubit concentration QC.'))
        g.mark_terminal(Terminal(tape.id, Disposition.QC, 'TapeStation size QC.'))
        g.sequence(sequencing, SequencingPlan(library=FINAL_LIBRARY,
            limitation=SEQUENCING_UNAVAILABLE, read_lengths={'Read 1': 100}, acquired_roles=('Read 1',)))
        g.declare_reviewed_scope(tuple(f'{prefix}_{key}' for key in independent_preparation), g.authority)

    g.declare_reviewed_scope(('mspi', 'red_borohydride', 'red_reduction_condition', 'red_reduced', 'red_reduce',
                              'red_acetate', 'red_quench_condition', 'red_quenched', 'red_quench_reduction'),
                             g.authority)
    return g.require_publishable()

def render_page():
 from batch_page import render
 return render(sys.modules[__name__])
def selftest():
    from checks import Check
    graph = protocol_graph()
    check = Check()
    for prefix in ('red', 'bs'):
        upstream = f'{prefix}_sequencing_library'
        while (step := graph.producer_of(upstream)) is not None:
            upstream, = (port.material for port in step.inputs if port.role is R.TEMPLATE)
        check(f'{prefix} endpoint traces to its own DNA', upstream, f'{prefix}_dna')
    render_page()
    check.report()
