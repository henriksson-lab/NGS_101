"""CPT-seq: protein-held contiguity, two indexing tiers, source-limited PCR."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import (Construct, Scene, Segment, MolecularState, Workflow, complement_segments, feature, oligo, revcomp,
                      workflow_from_protocol_graph, workflow_panel, panel)
from page import head,info
from protocol_views import SequencingReadout, assemble_page
from protocol_graph import AnnotationSlot
from pcr import PCRGeometry,PCRPrimer
from protocol_model import role
from protocol_graph import (DepositedReadLayout,ProtocolGraph,InputRole as R,MaterialKind as K,StepKind as S,
    SequencingPlan,SourceItem,SourceCoverage,SourceDiscrepancy,SourceClaim,Terminal,Disposition,MolecularRelation)

PAGE_FILE='cpt-seq.html'
PUBLISHED_PDF = "https://web.stanford.edu/class/gene211/pdfs/Amini-haplotype-resolved-whole-genome-nature-genetics-2014.pdf"
COMPANION_SUPPLEMENT = (
    'https://genome.cshlp.org/content/suppl/2014/10/06/gr.178319.114.DC1/'
    'Supplemental_Material.pdf'
)
INDEX_SOURCE = "https://content.ilabsolutions.com/wp-content/uploads/2013/04/Illumina-adapter-Sequences.pdf#page=3"
SOURCE = "Amini et al. (2014), doi:10.1038/ng.3119, final published Online Methods and corrected Supplementary Figures 3–4/Table 4 (20 May 2015)"
INDEX_NOTICE = "Oligonucleotide sequences © 2007-2012 Illumina, Inc. All rights reserved."
PCR_I5 = "TAGATCGC"  # FC-121-1012 N501, Illumina 2012 letter p. 3
PCR_I7 = "TCGCCTTA"  # FC-121-1012 N701, primer strand (not sample-sheet orientation)
FORWARD = PCRPrimer("N501 PCR primer", il.P5 + PCR_I5 + nx.S5, anneal_nt=len(nx.S5))
REVERSE = PCRPrimer("N701 PCR primer", il.P7 + PCR_I7 + nx.S7, anneal_nt=len(nx.S7))
T5=('TATAGCCT','ATAGAGGC','CCTATCCT','GGCTCTGA','AGGCGAAG','TAATCTTA','CAGGACGT','GTACTGAC')
T7=('CGAGTAAT','TCTCCGGA','AATGAGCG','GGAATCTC','TTCTGAAT','ACGAATTC','AGCTTCAG','GCGCATTA','CATAGCCG','TTCGCGGA','GCGCGAGA','CTATCGCT')
CONNECTOR_A=nx.S5+'TCCACGC'
CONNECTOR_B=nx.S7+'CTGTCCCTGTCC'
FIGURE3_CONNECTOR_A='TCGTCGGCAGCGTCTGCACCC'  # corrected Supplementary Figure 3, rendered PDF p. 4
EXTENDED_A='GCGATCGAGGACGGC'+nx.ME
EXTENDED_B='CACCGTCTCCGCCTC'+nx.ME
KNOWN_PRIMERS=(sp.custom('Read 1','Extended ME A',EXTENDED_A,SOURCE),
               sp.custom('Read 2','Extended ME B',EXTENDED_B,SOURCE),
               sp.custom('Index 1 (i7)','Extended ME B reverse complement',revcomp(EXTENDED_B),SOURCE))
# INFERRED standard vendor chemistry (2026-12-20 rule): the final Online Methods name
# custom primers only for Read 1, Index 1 and Read 2 on a HiSeq 2000 with TruSeq v3 PE
# clustering. That forward-strand workflow primes the i5 index read from the grafted
# flow-cell P5 oligo, which reads PCR i5 before T5 as corrected Figure 4 reports.
INDEX2_P5 = sp.custom('Index 2 (i5)', 'flow-cell P5 oligo (HiSeq 2000 forward-strand i5 read)', il.P5,
                      'Illumina "Indexed Sequencing Overview Guide" #15057455; final Online Methods, '
                      'Cluster generation and sequencing',
                      'INFERRED: no custom Index 2 primer is listed; the grafted P5 oligo primes this read.')
RUN_PRIMERS = (*KNOWN_PRIMERS, INDEX2_P5)


GENOMIC_READ_LENGTHS = {'Read 1': 51, 'Read 2': 51}
RUN_LIMIT = ('Final published Methods specify HiSeq 2000 paired-end 51-base genomic reads, a custom '
             'recipe and custom primers for Read 1, Index 1 and Read 2. Corrected Figure 4 reports '
             'two bipartite index segments of 8 + 8 logical cycles. The companion study that reused '
             'the human libraries places dark cycles between the two components of each index. '
             'The Index 2 read from the flow-cell P5 oligo is inferred from the standard HiSeq '
             'forward-strand workflow. The dark spans shown are connector lengths computed on the '
             'A1/B1 reference; the original programmed cycle counts are not stated. The matched '
             'NA12878 archive run SRR1554094 stores fixed 51-base forward and reverse reads.')


def identity(part):
    return feature('cpt_partition_'+part.lower(),'linked_read_barcode','combinatorial',group='cpt_partition',part=part,
                   note='Four-part virtual/physical compartment identity; not a UMI or a guarantee of one molecule per partition')


def transposon(side,index):
    choices=T5 if side=='A' else T7 if side=='B' else ()
    if index not in choices:raise ValueError('Choose a source Table4 transposon member on the specified side')
    connector,extension=(CONNECTOR_A,EXTENDED_A) if side=='A' else (CONNECTOR_B,EXTENDED_B)
    return Construct((Segment('universal connector '+side,connector),
                      Segment('transposon '+side+' index',index,'cbc',feature=identity('T5' if side=='A' else 'T7')),
                      Segment('extended mosaic end '+side,extension)),name='Source transposon '+side)


def adapters():
    sc=Scene()
    for side,index in [('A',T5[0]),('B',T7[0])]:
        con=transposon(side,index)
        prefix=list(con)[:-1]+[Segment('extension flank '+side,con.segments[-1].top[:-len(nx.ME)]),Segment('ME '+side,nx.ME)]
        sc.strand(side,prefix,label='corrected Table4 '+side+' member1')
        sc.anneal('complement '+side,[Segment('pMENTS '+side,nx.ME_RC)],to=side,
                  pair=('pMENTS '+side,'ME '+side),mod5='5Phos',label='non-transferred ME oligo')
    return sc


@dataclass(frozen=True)
class ContiguityState:
    """Main-branch ordering, not a universal physical constraint or yield model.

    The source's pre-dilution SDS control is chemically possible but outside this
    represented post-dilution branch. No intact covalent backbone is implied.
    """
    associated: bool
    stage: str

    def __post_init__(self):
        if self.stage not in {'transposed','quenched','pooled','physical_well','released'}:
            raise ValueError('Unknown represented CPT stage')
        if type(self.associated) is not bool or self.associated != (self.stage!='released'):
            raise ValueError('Association must agree with the represented CPT stage')

    def advance(self,stage):
        permitted={'transposed':'quenched','quenched':'pooled','pooled':'physical_well'}
        if permitted.get(self.stage)!=stage:
            raise ValueError('CPT main branch requires quench,then pool,then physical allocation')
        return ContiguityState(True,stage)

    def dissociate(self):
        if self.stage!='physical_well':
            raise ValueError('Represented main branch requires physical allocation before SDS;pre-dilution control is outside this route')
        return ContiguityState(False,'released')

    def scene(self):
        sc=Scene()
        for key, side, index in (('first', 'A', T5[0]), ('second', 'B', T7[0])):
            tagged_end = transposon(side, index)
            adjacent = Segment('Unassigned genomic interval ' + side, 'X' * 12, placeholder=True)
            sc.strand(key, (*tagged_end, adjacent), label='INFERRED — fragment with one indexed end')
            sc.junction(key, tagged_end.segments[-1].name, adjacent.name, 'Transferred transposon end')
        sc.note('first', ('The fragments remain associated by bound transposase.'
                          if self.associated else 'The indexed fragments are now physically separate.'))
        sc.note('second', 'The opposite ends and fragment count remain unassigned.')
        return sc


def adapter_template():
    """Reference duplex after initial extension of an A1/B1 fragment."""
    left = transposon("A", T5[0])
    right = transposon("B", T7[0])
    parts = [Segment(part.name, part.top, part.tag, feature=part.feature, inferred=True)
             for part in left]
    parts.append(role("genomic insert of unassigned sequence and length", inferred=True))
    parts.extend(Segment(part.name + " reverse complement", revcomp(part.top),
                         part.tag, feature=part.feature, inferred=True)
                 for part in reversed(right.segments))
    return Construct(parts, name="INFERRED — extended A1/B1 example before indexed PCR")


def final_reference():
    """Add the 5′ tails of the same historical primers whose 3′ regions land."""
    return Construct(
        (Segment("P5", il.P5, "p5", inferred=True),
         Segment("PCR N501 index", PCR_I5, "cbc", feature=identity("P5"), inferred=True),
         *adapter_template().segments,
         Segment("PCR N701 index reverse complement", revcomp(PCR_I7), "cbc",
                 feature=identity("P7"), inferred=True),
         Segment("P7 reverse complement", il.P7_RC, "p7", inferred=True)),
        name="INFERRED — A1/B1 transposons and example N501/N701 physical-well indexes",
    )


def index_connector_spans(reference):
    spans = {}
    for part in reference:
        if part.feature is not None:
            spans[part.feature.part] = reference.span(part.name)
    i7_gap = spans['P7'][0] - spans['T7'][1]
    i5_gap = spans['T5'][0] - spans['P5'][1]
    return i7_gap, i5_gap


def index1_reference_spans(reference):
    """Walk the known primer site without assigning instrument cycle numbers."""
    primer = KNOWN_PRIMERS[2]
    reach = sum(len(part.top) for part in reference if part.feature and part.feature.part in ('T7', 'P7'))
    i7_gap, _ = index_connector_spans(reference)
    spans = sp.feature_spans(reference, (primer,), {primer.role: reach + i7_gap})
    if [span.feature.part for span in spans] != ['T7', 'P7']:
        raise ValueError('The published Index 1 primer must encounter T7 before PCR i7')
    return spans


def index_primer_state(side):
    primer = FORWARD if side == "i5" else REVERSE
    arm, prefix, index, part = (nx.S5, il.P5, PCR_I5, "P5") if side == "i5" else (nx.S7, il.P7, PCR_I7, "P7")
    return Construct((Segment(part + " flow-cell arm", prefix),
                      Segment(primer.name + " index", index, "cbc", feature=identity(part)),
                      Segment(primer.name + " connector-binding tract", arm)),
                     name=primer.name)


def protocol_graph():
    g=ProtocolGraph('CPT-seq — representative transposition/physical-well route',authority=SOURCE)
    native = Scene.duplex((Segment('High-molecular-weight human DNA', 'X' * 24, placeholder=True),))
    dna=g.input('hmw_dna','High-molecular-weight human DNA; one of96 transposition reactions',
                K.BIOLOGICAL, state=native, primary=True)
    stock=g.input('adapter_stock','Representative corrected Table4 A1/B1 oligos annealed to pMENTS',K.ADAPTER,state=adapters())
    protein=g.input('tn5_protein','EZ-Tn5 protein; source adapter loading37C1h',K.MOLECULAR)
    loaded=g.product('loaded','Loaded transposome stock; exact dimer composition unassigned',K.MOLECULAR,state=adapters())
    g.react('load','Anneal adapters and load indexed transposome stocks',S.BINDING,((stock,R.TEMPLATE),(protein,R.STRUCTURAL)),(loaded,))
    stock_for_loading = g.product('working_transposome_stock', 'Retained transposome material for the working plate',
                                  K.MOLECULAR, state=loaded.state)
    qc_aliquot = g.product('transposome_qc', 'Analytical aliquot for the reported 8% TBE gel', K.QC)
    g.react('allocate_transposome_qc', 'Separate a transposome aliquot for gel quality assessment',
            S.SPLIT, ((loaded,R.TEMPLATE),), (stock_for_loading,qc_aliquot),source=SOURCE)
    g.mark_terminal(Terminal(qc_aliquot.id,Disposition.QC,'Source 8% TBE gel assessment outside tagmentation.'))
    adapter_ends=g.product('loaded_ends','Transferred ends in the loaded transposome stock',K.ADAPTER,state=loaded.state)
    enzyme=g.product('tn5_activity','Tn5 catalyst in the same loaded transposome stock',K.CATALYST)
    g.react('loaded_components','Identify the catalyst and ends in the same transposome stock',S.GENERIC,
            ((stock_for_loading,R.TEMPLATE),),(adapter_ends,enzyme),changes_molecule=False)
    condition=g.input('tagment_condition','1ng DNA/20uL TD buffer;2.5pmol complex;55C10min',K.CONDITION)
    complex_state=ContiguityState(True,'transposed')
    complexes=g.product('complexes','Transposed DNA retaining protein-held contiguity',K.MOLECULAR,state=complex_state.scene(),chemical_state=complex_state)
    g.react('transpose','Transpose before pooling or dilution; bound transposase remains',S.TAGMENTATION,
            ((dna,R.TEMPLATE),(adapter_ends,R.STRUCTURAL),(enzyme,R.CATALYST),(condition,R.CONDITION)),(complexes,))
    edta=g.input('edta','Equal volume40mM EDTA pH8;37C15min; no SDS yet',K.CONDITION)
    quenched_state=complex_state.advance('quenched')
    stopped=g.product('stopped','EDTA-quenched associated complexes',K.MOLECULAR,state=quenched_state.scene(),chemical_state=quenched_state)
    g.react('quench','Quench transposition without assuming protein dissociation',S.QUENCHING,((complexes,R.TEMPLATE),(edta,R.CONDITION)),(stopped,))
    transfer=g.product('transposition_transfer','20 µL from the representative quenched well',K.MOLECULAR,
                       state=stopped.state,chemical_state=quenched_state)
    transposition_remainder=g.product('transposition_remainder','Remaining 20 µL of the quenched well',
                                      K.MOLECULAR,state=stopped.state,chemical_state=quenched_state)
    g.react('allocate_transposition_pool','Transfer 20 µL from the 40 µL quenched well',S.SPLIT,
            ((stopped,R.TEMPLATE),),(transfer,transposition_remainder))
    g.mark_terminal(Terminal(transposition_remainder.id,Disposition.UNRESOLVED,
                             'Untransferred stock after aliquoting; its fate remains open.'))
    others=g.input('other_transposition_wells','Corresponding products of other95 source transposition reactions',K.MOLECULAR)
    pooled_state=quenched_state.advance('pooled')
    pooled=g.product('pooled','Pool of96 transposition-index pairs; contiguity preserved operationally',K.MOLECULAR,state=pooled_state.scene(),chemical_state=pooled_state)
    g.react('pool_transposition','Pool the source transposition aliquots before dilution',S.POOL,((transfer,R.TEMPLATE),(others,R.TEMPLATE)),(pooled,))
    allocation=g.input('allocation','25pg/uL pool diluted to1pg/uL TE;10pg per physical well;96wells',K.CONDITION)
    allocated_state=pooled_state.advance('physical_well')
    aliquot=g.product('aliquot','Representative physical-well aliquot',K.MOLECULAR,state=allocated_state.scene(),chemical_state=allocated_state)
    reserve=g.product('other_aliquots','Other physical-well aliquots; handled by the same source procedure',K.MOLECULAR,state=allocated_state.scene())
    g.react('allocate_wells','Dilute and allocate while transposase association remains',S.SPLIT,((pooled,R.TEMPLATE),(allocation,R.CONDITION)),(aliquot,reserve))
    g.mark_terminal(Terminal(reserve.id,Disposition.STORED,'Other wells are outside this representative molecular route; their amplified libraries enter the final pool as declared input.'))
    blocker=g.input('i7_blocker','Nextera i7 primer already in physical wells; also serves as surface blocker',K.OLIGO,state=index_primer_state('i7'),source=INDEX_SOURCE)
    blocking=g.input('surface_blocking','Preloaded source i7 primer and BSA provide nonspecific surface blocking; no covalent incorporation at SDS step',K.CONDITION)
    sds=g.input('sds','2uL1%SDS per source well;55C15min',K.CONDITION)
    free=allocated_state.dissociate()
    released=g.product('released','Released adapter-tagged fragments within one physical well',K.MOLECULAR,state=free.scene(),chemical_state=free)
    g.react('dissociate','Remove transposase association only after compartmentalization',S.DEPROTEINIZATION,
            ((aliquot,R.TEMPLATE),(blocking,R.CONDITION),(sds,R.CONDITION)),(released,))
    i5=g.input('pcr_i5','Historical FC-121-1012 i5 primer, N501 example',K.OLIGO,state=index_primer_state('i5'),source=INDEX_SOURCE)
    npm=g.input('npm','Nextera PCR Master Mix FC-121-1031; same well for initial extension and PCR',K.CATALYST)
    water = g.input('pcr_water', 'Water added with the PCR master mix', K.CONDITION,
                    source=SOURCE)
    pcr_inputs = ((i5,R.STRUCTURAL),(blocker,R.STRUCTURAL),(npm,R.CATALYST),(water,R.CONDITION))
    extended=g.product('extended','INFERRED — extended A1/B1 example',
                       K.MOLECULAR,state=adapter_template(),inferred=True)
    carried_inputs = tuple(
        (g.product('carried_' + stock.id, stock.label + ' carried in the same well',
                   stock.kind, state=stock.state), role)
        for stock, role in pcr_inputs
    )
    g.react('initial_extension','INFERRED — complete the adapter-bearing duplex in the initial extension',
            S.EXTENSION,((released,R.TEMPLATE),*pcr_inputs),
            (extended, *(component for component, _ in carried_inputs)))
    amplified=g.product('amplified','PCR mixture with a conditional A/B product shown',K.MOLECULAR,
                        state=final_reference(),inferred=True)
    g.react('pcr','INFERRED — add physical-compartment PCR index pair',S.PCR,
            ((extended,R.TEMPLATE),*carried_inputs),(amplified,),
            geometry=PCRGeometry.exact(extended.state, FORWARD, REVERSE,
                statement="Figure 3 and the corrected Table 4 specify the A/B connector order. "
                          "The 2012 Illumina FC-121-1012 letter gives both connector-binding primer "
                          "ends. The duplex is the intended A1/B1 example after initial extension. "
                          "N501/N701 illustrate kit members, and no experimental well is assigned."),
            relations=(MolecularRelation.PCR_PRODUCT,))
    other_libs=g.input('other_libraries','Corresponding indexed PCR products from other physical wells',K.MOLECULAR)
    all_libs=g.product('all_libraries','Pooled physical-well PCR products',K.MOLECULAR,state=final_reference(),inferred=True)
    pcr_transfer=g.product('pcr_transfer','50 µL from the representative PCR',K.MOLECULAR,
                           state=amplified.state,inferred=True)
    pcr_remainder=g.product('pcr_remainder','Remaining 50 µL of the representative PCR',
                            K.MOLECULAR,state=amplified.state,inferred=True)
    g.react('allocate_pcr_pool','Transfer 50 µL from the 100 µL PCR well',S.SPLIT,
            ((amplified,R.TEMPLATE),),(pcr_transfer,pcr_remainder))
    g.mark_terminal(Terminal(pcr_remainder.id,Disposition.UNRESOLVED,
                             'Untransferred PCR stock; its fate remains open.'))
    g.react('pool_pcr','Pool the 50 µL contributions from the indexed wells',S.POOL,((pcr_transfer,R.TEMPLATE),(other_libs,R.TEMPLATE)),(all_libs,))
    column = g.input('column', 'Zymo-Spin Clean & Concentrator-500 column', K.SELECTION)
    binding_buffer = g.input('column_binding_buffer', 'Zymo DNA binding buffer', K.CONDITION)
    bound = g.product('column_bound', 'Pooled CPT library retained on the Zymo-Spin column',
                      K.MOLECULAR, state=final_reference(), inferred=True)
    flowthrough = g.product('column_flowthrough', 'Removed column flowthrough', K.WASTE)
    g.react('bind_column', 'Bind the pooled libraries to the Zymo-Spin column', S.CLEANUP,
            ((all_libs, R.TEMPLATE), (binding_buffer, R.CONDITION), (column, R.SELECTION)),
            (bound, flowthrough))
    g.discard(flowthrough, 'Removed column flowthrough.')
    wash = g.input('column_wash_buffer', 'Two washes with Zymo wash buffer', K.CONDITION)
    washed = g.product('column_washed', 'CPT library retained on the washed column',
                       K.MOLECULAR, state=bound.state, inferred=True)
    wash_waste = g.product('column_waste', 'Removed wash fractions', K.WASTE)
    g.react('wash_column', 'Wash the retained CPT library twice', S.CLEANUP,
            ((bound, R.TEMPLATE), (wash, R.CONDITION)), (washed, wash_waste))
    g.discard(wash_waste, 'Removed column wash fractions.')
    eluent = g.input('column_elution_buffer', 'Zymo elution buffer', K.CONDITION)
    library = g.product('library', 'Eluted pooled CPT library; conditional assembly only',
                        K.LIBRARY, state=washed.state, inferred=True)
    g.react('cleanup', 'Recover the purified pooled library in the column eluate', S.GENERIC,
            ((washed, R.TEMPLATE), (eluent, R.CONDITION)), (library,), changes_molecule=False)
    assay_sample=g.product('library_qc_sample','Analytical aliquot of purified CPT library',K.MOLECULAR)
    for_sequence=g.product('retained_library_stock','Retained purified CPT library for sequencing',
                           K.LIBRARY,state=library.state)
    g.react('library_qc_allocation','Allocate purified library for Bioanalyzer and sequencing',S.SPLIT,
            ((library,R.TEMPLATE),),(assay_sample,for_sequence))
    assay=g.input('bioanalyzer','Agilent High Sensitivity Bioanalyzer assay',K.CONDITION)
    qc=g.product('library_qc','Library quality and insert-size readout',K.QC)
    g.react('library_size_assay','Measure library quality and insert sizes',S.GENERIC,
            ((assay_sample,R.TEMPLATE),(assay,R.CONDITION)),(qc,), changes_molecule=False)
    g.mark_terminal(Terminal(qc.id,Disposition.QC,'Analytical contribution outside the sequencing stock.'))
    clustering_source = 'Published Online Methods, Sequencing; associated PMC4409979 JATS line 130'
    rsb = g.input('clustering_rsb', 'RSB to dilute the purified library to 800 pM',
                  K.CONDITION, source=clustering_source)
    diluted = g.product('diluted_library', 'CPT library diluted for clustering', K.LIBRARY,
                        state=for_sequence.state)
    g.react('dilute_library', 'Dilute the retained library in RSB', S.GENERIC,
            ((for_sequence,R.TEMPLATE),(rsb,R.CONDITION)),(diluted,),
            changes_molecule=False,source=clustering_source)
    denaturation_input = g.product('denaturation_input', '10 µL of the 800 pM library',
                                   K.LIBRARY, state=diluted.state)
    diluted_remainder = g.product('diluted_library_remainder',
                                  'Any untransferred diluted library; total volume unspecified',
                                  K.LIBRARY, state=diluted.state)
    g.react('allocate_denaturation', 'Take 10 µL from the diluted library', S.SPLIT,
            ((diluted,R.TEMPLATE),), (denaturation_input,diluted_remainder),
            source=clustering_source)
    g.mark_terminal(Terminal(diluted_remainder.id, Disposition.UNRESOLVED,
                             'The source does not give the starting diluted volume or any remainder fate.'))
    naoh = g.input('clustering_naoh', '10 µL of 0.1 N NaOH for 5 min at room temperature',
                   K.CONDITION, source=clustering_source)
    reference = denaturation_input.state
    opposite = Construct(list(reversed(complement_segments(reference.segments))),
                         name='INFERRED — opposing reference strand')
    sense_state = Scene()
    sense_state.strand('sense', reference.segments, label=reference.name)
    antisense_state = Scene()
    antisense_state.strand('antisense', opposite.segments, label=opposite.name)
    sense = g.product('denatured_sense', 'One strand class in the denatured library',
                      K.MOLECULAR, state=sense_state, inferred=True)
    antisense = g.product('denatured_antisense', 'Opposing strands in the same denatured library',
                          K.MOLECULAR, state=antisense_state, inferred=True)
    g.react('denature_library', 'Denature the diluted library with NaOH', S.STRAND_SEPARATION,
            ((denaturation_input,R.TEMPLATE),(naoh,R.CONDITION)),(sense,antisense),source=clustering_source)
    ht1 = g.input('hybridization_buffer', '980 µL chilled HT1 hybridization buffer', K.CONDITION,
                  source=clustering_source)
    loading_state = Scene()
    loading_state.strand('sense', reference.segments, label=reference.name)
    loading_state.strand('antisense', opposite.segments, label=opposite.name)
    loading = g.product('clustering_input', 'Denatured library in loading buffer',
                        K.LIBRARY, state=loading_state, inferred=True)
    g.react('resuspend_library', 'Resuspend in chilled HT1 for loading', S.GENERIC,
            ((sense,R.TEMPLATE),(antisense,R.TEMPLATE),(ht1,R.CONDITION)),(loading,),
            changes_molecule=False,source=clustering_source)
    strip = g.input('strip_tube_allocation', 'Eight-well strip tube for denatured library aliquots',
                    K.CONDITION, source=clustering_source)
    strip_stock = g.product('strip_tube_library', 'Selected denatured contribution in the cBot strip',
                            K.LIBRARY, state=loading.state)
    strip_other = g.product('other_strip_contributions', 'Other aliquots in the loading strip',
                            K.LIBRARY, state=loading.state)
    g.react('allocate_clustering_strip', 'Distribute the denatured library into the eight-well strip',
            S.SPLIT, ((loading,R.TEMPLATE),(strip,R.CONDITION)), (strip_stock,strip_other),
            changes_molecule=False, source=clustering_source)
    g.mark_terminal(Terminal(strip_other.id,Disposition.UNRESOLVED,
                             'Other strip aliquots are outside the illustrated loading path; exact well allocation remains open.'))
    cluster_kit = g.input('cluster_kit', 'TruSeq v3 PE Cluster Kit PE-401-3001', K.CATALYST,
                          source=clustering_source)
    first_primer = g.input('cluster_read1_primer', 'Custom Read 1 primer from Supplementary Table 4',
                           K.OLIGO,state=Construct([Segment('Extended ME A',EXTENDED_A)]),
                           source=clustering_source)
    cluster_conditions = g.input(
        'cluster_conditions', 'Source clustering concentrations: 8 pM library and 0.5 µM custom Read 1 primer',
        K.CONDITION, source=clustering_source)
    flow_cell = g.input('hi_seq_pe_v3_flow_cell', 'HiSeq paired-end v3 flow cell', K.CONDITION,
                        source=clustering_source)
    clustered_view = Scene()
    template_parts = complement_segments(reference.segments)
    cluster_site, = [part for part in template_parts if part.name == "extended mosaic end A'"]
    cluster_primer = Segment('Published custom Read 1 primer', EXTENDED_A)
    clustered_view.strand('clustered template', template_parts, rev=True,
                          label='INFERRED — companion A1/B1 strand on the flow cell')
    clustered_view.anneal('read1 primer', [cluster_primer], to='clustered template',
                           pair=(cluster_primer.name, cluster_site.name))
    clustered_view.note('read1 primer', 'The published primer is present in cBot loading. This '
                        'contact is derived on the reference molecule. The native tether and '
                        'cluster occupancy remain unassigned.')
    clustered = g.product('clustered_flow_cell', 'Library clustered on a HiSeq paired-end v3 flow cell',
                          K.LIBRARY, state=clustered_view, inferred=True, source=clustering_source)
    g.react('generate_clusters', 'Generate clusters on cBot with the custom Read 1 primer',
            S.EXTENSION,((strip_stock,R.TEMPLATE),(cluster_kit,R.CATALYST),
                         (first_primer,R.STRUCTURAL),(cluster_conditions,R.CONDITION),
                         (flow_cell, R.CONDITION)),
            (clustered,),source=clustering_source)
    g.declare_reviewed_scope(('clustering_rsb','dilute_library','allocate_denaturation','clustering_naoh','denature_library',
                              'hybridization_buffer','resuspend_library','strip_tube_allocation','allocate_clustering_strip','cluster_kit',
                              'cluster_read1_primer','cluster_conditions','generate_clusters',
                              flow_cell.id, clustered.id),clustering_source)
    platform = g.input('hiseq_2000', 'Illumina HiSeq 2000', K.CONDITION,
                       source=clustering_source)
    index_primer = g.input('custom_index1_primer', 'Table S4 custom Index 1 primer', K.OLIGO,
                           state=Construct([Segment('Extended ME B reverse complement', revcomp(EXTENDED_B))]),
                           source=clustering_source)
    second_primer = g.input('custom_read2_primer', 'Table S4 custom Read 2 primer', K.OLIGO,
                            state=Construct([Segment('Extended ME B', EXTENDED_B)]), source=clustering_source)
    acquired = g.product('library_for_sequencing', 'Clustered flow cell at HiSeq 2000 acquisition',
                         K.LIBRARY, state=clustered.state, inferred=clustered.inferred)
    g.react('load_hiseq', 'Submit the clustered flow cell with the reported custom sequencing primers',
            S.GENERIC, ((clustered, R.TEMPLATE), (index_primer, R.STRUCTURAL),
                        (second_primer, R.STRUCTURAL), (platform, R.CONDITION)),
            (acquired,), changes_molecule=False, source=clustering_source)
    g.declare_reviewed_scope(('hiseq_2000', 'custom_index1_primer', 'custom_read2_primer', 'load_hiseq'),
                             clustering_source + '; Supplementary Table 4')
    g.sequence(acquired,SequencingPlan(library=final_reference(),primers=RUN_PRIMERS,
        acquired_roles=(*GENOMIC_READ_LENGTHS, "Index 1 (i7)", "Index 2 (i5)"),
        read_lengths=GENOMIC_READ_LENGTHS,
        deposited_reads=(DepositedReadLayout('SRR1554094', (('Read 1', 51), ('Read 2', 51)),
                                             'https://www.ncbi.nlm.nih.gov/sra/SRR1554094'),),
        read_uses={"Index 1 (i7)": "extract", "Index 2 (i5)": "extract"},limitation=RUN_LIMIT))
    g.declare_reviewed_scope(('hmw_dna','adapter_stock','tn5_protein','tn5_activity','loaded','load','allocate_transposome_qc','loaded_components','tagment_condition','complexes','transpose','edta','stopped','quench','allocate_transposition_pool','other_transposition_wells','pooled','pool_transposition','allocation','aliquot','other_aliquots','allocate_wells','i7_blocker','surface_blocking','sds','released','dissociate','pcr_i5','npm','pcr_water','initial_extension','extended','amplified','pcr','other_libraries','all_libraries','allocate_pcr_pool','pool_pcr','column','column_binding_buffer','bind_column','column_wash_buffer',
                              'wash_column','column_elution_buffer','library','column_waste','cleanup','library_qc_allocation','bioanalyzer','library_size_assay','library_for_sequencing'),SOURCE)
    g.add_source_item(SourceItem(
        'physical_well_index_pair', 'Native PCR physical-well index assignment',
        'The final Methods name FC-121-1012 and use 8 i5 x 12 i7 PCR primers for 96 unique '
        'physical-well pairs. The companion supplement lists the PCR A-H and 1-12 index sets '
        '(N501-N508, N701-N712). Each well carries one pair; N501/N701 is the representative well.'))
    g.add_source_item(SourceItem(
        'index2_priming', 'Native Index 2 primer and occupied interval',
        'Corrected Figure 4 defines the second bipartite index segment (PCR i5 then T5). The final '
        'Methods list custom primers for Index 1 and Read 2 only, on HiSeq 2000 with TruSeq v3 PE '
        'clustering; the forward-strand workflow primes Index 2 from the flow-cell P5 oligo (inferred).'))
    g.add_source_item(SourceItem(
        'dark_cycle_program', 'Programmed dark and acquisition cycles',
        'The companion study reuses the human libraries and identifies separated index blocks. '
        'The exact programmed dark-cycle lengths and the original physical mask remain open.'))
    g.annotate(SourceDiscrepancy(
        'adapter_stock', 'Universal connector A differs between Figure 3 and Table 4',
        (SourceClaim('Corrected Supplementary Figure 3 (publisher supplement PDF p. 4)',
                     'Universal connector A printed as ' + FIGURE3_CONNECTOR_A),
         SourceClaim('Corrected Supplementary Table 4 workbook, rows P5_i5_1-8_Universal_Connector_A_C15_ME',
                     'Universal connector A ordered as ' + CONNECTOR_A)),
        'The model uses the workbook oligo sequence.',
        'The workbook lists every ordered transposon oligo; the figure is a schematic. Both values are '
        'printed in the rendered originals. Connector B agrees between the two locations.',
        'Which string was synthesized, and whether the PCR i5 primer overlaps the differing bases, '
        'is not stated. The Nextera i5 primer lands on the first 14 connector bases, which agree.'))
    g.cover_source_item(SourceCoverage('physical_well_index_pair', 'modelled', 'pcr'))
    g.cover_source_item(SourceCoverage('index2_priming', 'modelled', 'library_for_sequencing'))
    g.cover_source_item(SourceCoverage(
        'dark_cycle_program', 'excluded',
        reason='Final Online Methods, corrected Supplementary Figure 4 and the companion six-read '
               'supplement were read: they give the logical 8 + 8 index cycles and the position '
               'of the dark intervals but not the programmed dark-cycle counts. The page shows the '
               'connector lengths computed on the A1/B1 reference and states that the original '
               'program is unassigned.'))
    return g


def oligos():
    rows=[]
    for side,choices in [('A',T5),('B',T7)]:
        rows.extend(oligo('transposon '+side+str(i+1),list(transposon(side,x))) for i,x in enumerate(choices))
    return (*rows,oligo('pMENTS',[Segment('ME complement',nx.ME_RC)],mods='5Phos'),
            oligo('Read1 extended ME A',[Segment('source run primer',EXTENDED_A)]),
            oligo('Read2 extended ME B',[Segment('source run primer',EXTENDED_B)]),
            oligo('Index1 primer',[Segment('source run primer',revcomp(EXTENDED_B))]),
            oligo(FORWARD.name, index_primer_state('i5').segments),
            oligo(REVERSE.name, index_primer_state('i7').segments))


def render_page():
    g = protocol_graph()
    plan = g.sequencing['library_for_sequencing']
    reference = plan.library
    i7_gap, i5_gap = index_connector_spans(reference)
    t7, p7 = index1_reference_spans(reference)
    start = g.materials['hmw_dna'].state
    route = Workflow(MolecularState('High-molecular-weight human genomic DNA', tuple(start.rows())),
                     track_graph=False)
    for key, title, caption in (
        ('complexes', 'Transposition adds the first pair of compartment codes',
         'The transferred A and B ends carry T5 and T7. Bound transposase holds neighboring fragments in association.'),
        ('aliquot', 'Associated fragments enter new physical wells',
         'Pooling and redistribution establish the second partitioning tier before release.'),
        ('released', 'Dissociation releases the separate tagged fragments',
         'The fragments now share a physical well. Their individual transposition codes stay attached.'),
        ('extended', 'INFERRED — extension completes the adapter-bearing duplex',
         'The A1/B1 reference derives its two PCR footprints from the copied connector ends.'),
        ('amplified', 'INFERRED — indexed PCR adds a second pair of codes',
         'The PCR tags distinguish the physical wells. Their combination with T5 and T7 identifies the linked-read partition.'),
        ('library', 'The pooled sequencing library retains both barcode tiers',
         'The four-component layout persists through cleanup. The displayed kit members illustrate the structure.'),
    ):
        state = g.materials[key].state
        if isinstance(state, Construct):
            state = Scene.duplex(list(state), unpaired=tuple(seg.name+"'" for seg in state if seg.is_role_token()))
        route.react(title, state.rows(), name=title, note=caption)
    readout = SequencingReadout(
        'library_for_sequencing',
        caption='INFERRED — A1/B1 transposons and N501/N701 physical-well example with four compartment codes',
        after_html=(
            f'<p>Index 1 reads T7 at extension bases {t7.cycles}, crosses {i7_gap} connector bases, '
            f'then reads PCR i7 at {p7.cycles}. Index 2 reads PCR i5, crosses {i5_gap} connector bases, '
            'then reads T5. Corrected Figure 4 reports these as cycles 52–67 and 68–83 (8 + 8 each); '
            'the companion study places dark cycles between the components. The dark spans are computed '
            'on this reference; the original programmed counts are not stated.</p>'))
    return assemble_page(g, (
        head('CPT-seq'), '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>CPT-seq</h1>',
        '<p class="research-notes"><a href="01_cpt-seq.html">Research notes</a></p>',
        '<p>Indexed Tn5 transposition marks long human DNA while bound transposase keeps the '
        'fragments associated. Dilution into physical wells and indexed PCR then add a second '
        'code pair, so four index components identify one of 9,216 virtual partitions. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        info('Amini et al. (2014) final Online Methods and corrected Supplementary Figures 3–4 and Table 4. '
             'The PCR stage, extension product and Index 2 priming are inferred from the Nextera kit '
             'and the HiSeq forward-strand workflow. N501/N701 and A1/B1 illustrate one well.'),
        AnnotationSlot.INTRO,
        '<h2>From the transposition well to the four-code library</h2>', workflow_panel(route),
        '<details><summary>Full transposition, allocation, PCR and cluster preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g,'library_for_sequencing')), '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        readout,
        '<details><summary>Source oligos</summary>',
        *oligos(),
        info(f'<a href="{PUBLISHED_PDF}">Final published Online Methods</a> · '
             f'<a href="{INDEX_SOURCE}">Illumina September 2012 letter, p. 3</a> · '
             f'<a href="{COMPANION_SUPPLEMENT}">Companion six-read supplement</a>. {INDEX_NOTICE}'),
        '</details>', '</main>',
    ))

SOURCE_OLIGO_EXCEPTIONS = {
    material: "Illumina September 2012 p. 3 prints a primer framework and its index in separate "
              "table columns. The source self-test assembles the matched order from those entries."
    for material in ("i7_blocker", "pcr_i5")
}


def selftest():
    import re
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();source=Source(sources_root()/HERE.parent.name/'ng.3119_41588_2014_BFng3119_MOESM2_ESM.xlsx.txt','corrected publisher Table4 with20May2015 notice')
    if have(c,source,label='CPT corrected source oligos'):
        text=re.sub(r'\s+','',source.path.read_text())
        for side,choices in [('A',T5),('B',T7)]:
            for i,x in enumerate(choices):c('source transferred '+side+str(i+1),transposon(side,x).top() in text,True)
        for name,seq in [('R1',EXTENDED_A),('R2',EXTENDED_B),('I1',revcomp(EXTENDED_B)),('ME','5Phos/'+nx.ME_RC)]:c('source '+name,seq in text,True)
    letter = Source(sources_root() / HERE.parent.name / 'Illumina-adapter-Sequences.pdf.txt',
                    INDEX_SOURCE)
    if have(c, letter, label='Original September 2012 Illumina index letter'):
        page = next((p for p in letter.path.read_text().split('\f')
                     if 'Nextera® Index Kit - PCR primers' in p), '')
        for side, member in (('i5', 'N501'), ('i7', 'N701')):
            framework = re.search(r'([ACGT]+)\[' + side + r'\]([ACGT]+)', page)
            # PDF text extraction preserves columns as separate blocks.
            column = re.search(r'^([ACGT]{8})\n(?:[ACGT]{8}\n){7}\n' + member,
                               page, re.MULTILINE)
            expected = framework[1] + column[1] + framework[2] if framework and column else ''
            c('Source-assembled primer ' + member, index_primer_state(side).top(), expected)
    g=protocol_graph()
    c('SDS receives a physical-well aliquot, not the pre-dilution pool',g.steps['dissociate'].inputs[0].material,'aliquot')
    c('Preloaded i7 stays in the same well through extension and PCR',
      (g._consumers['i7_blocker'], g.producer_of('carried_i7_blocker').id,
       g._consumers['carried_i7_blocker']),
      (['initial_extension'], 'initial_extension', ['pcr']))
    try:ContiguityState(True,'transposed').dissociate()
    except ValueError:rejected=True
    else:rejected=False
    c('Main-branch construction rejects SDS before physical allocation',rejected,True)
    c('Quench preserves association and SDS explicitly removes it',
      (g.materials['stopped'].chemical_state.associated,g.materials['released'].chemical_state.associated),(True,False))
    c('Four partition components retain one group and distinct roles',
      sorted(s.feature.part for s in final_reference() if s.feature),['P5','P7','T5','T7'])
    c('Bioanalyzer readout is analytical and outside the sequencing stock',
      (g.terminals['library_qc'].disposition, tuple(g.sequencing)),
      (Disposition.QC, ('library_for_sequencing',)))
    c('The 2014 dark-cycle program stays an explicit exclusion, not a modelled value',
      g.source_coverage['dark_cycle_program'].disposition, 'excluded')
    c('Index 2 starts on PCR i5 from the flow-cell P5 oligo, then reaches T5',
      [span.feature.part for span in sp.feature_spans(final_reference(), (INDEX2_P5,), {'Index 2 (i5)': 16 + index_connector_spans(final_reference())[1]})],
      ['P5', 'T5'])
    c('Known source run primers land on the conditional source reference',
      sp.verify(final_reference(),KNOWN_PRIMERS,required_roles=()),[])
    c.report()
