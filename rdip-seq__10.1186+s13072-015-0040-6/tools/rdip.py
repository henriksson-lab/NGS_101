"""Published RDIP source scope; native hybrid and directional-copy limits stay local."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, panel, revcomp)
from endprep import ligation_product_scene
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SourceItem, SourceClaim, SourceDiscrepancy, DepositedReadLayout,
                            SequencingPlan, Terminal, Disposition, SourceCoverage)
from adapter_ligation import AdapterLigationGeometry
from illumina import INDEX1_PRIMER, P5, P7, P7_RC, TRUSEQ_P5_FULL
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
import seqprimers as sp

PAGE_FILE='rdip.html'
SOURCE='Nadel et al.2015,10.1186/s13072-015-0040-6; published main Methods202–216; SI1pp19–24; SI2TableS4'
SAMPLE=feature('rdip.sample','sample_index','whitelist',whitelist='Published SI2 TableS4',note='Published TableS4 prints six fixed bases plus a parenthesized seventh. Physical placement/acquired cycle count unassigned.')
INDEX_ROWS=(('IMR-90 Input',5,'ACAGTG(A)'),('HEK 293T Input',6,'GCCAAT(A)'),('HEK 293T RDIP',12,'CTTGTA(A)'),('IMR-90 RDIP',19,'GTGAAA(C)'))


def unknown(label):
    sc=Scene();sc.strand('population',[Segment(label,'[source population; positions and ends unassigned]',placeholder=True)]);return sc


# Representative hybrid: the main Results confirm RDIP enrichment of the telomeric
# TERRA-associated R-loop with a (TTAGGG)n probe. TERRA RNA is UUAGGG repeats and
# pairs with the C-rich DNA strand.
TERRA_DNA = 'CCCTAACCCTAA'
TERRA_RNA = revcomp(TERRA_DNA).replace('T', 'U')
WINDOW = 'Telomeric C-strand window'
ILLUMINA_ADAPTERS = ('Illumina Adapter Sequences, TruSeq Single Indexes (support-docs.illumina.com '
                     'SingleIndexes.htm): TruSeq Universal Adapter and Index Adapter 19')
UNIVERSAL = TRUSEQ_P5_FULL
INDEX19_ADAPTER = 'GATCGGAAGAGCACACGTCTGAACTCCAGTCACGTGAAACGATCTCGTATGCCGTCTTCTGCTTG'


def insert_segments(copy=False):
    """Original DNA strand (5′→3′) around the representative telomeric window."""
    window_bottom = TERRA_RNA[::-1] if copy else None
    return [Segment('Genomic flank', 'XXXX', placeholder=True),
            Segment(WINDOW, TERRA_DNA, bottom=window_bottom,
                    note='Representative TERRA R-loop DNA strand (Results; (TTAGGG)n dot blot)'),
            Segment('Opposite genomic flank', 'XXXX', placeholder=True)]


def selected_hybrid():
    view = Scene()
    dna = insert_segments()
    rna = [Segment('Genomic flank RNA', 'xxxx', placeholder=True),
           Segment('TERRA RNA window', TERRA_RNA, note='UUAGGG repeats of TERRA'),
           Segment('Opposite flank RNA', 'xxxx', placeholder=True)]
    view.strand('genomic DNA', dna, label='Selected native genomic DNA strand')
    view.anneal('source RNA', rna, to='genomic DNA', pair=('TERRA RNA window', WINDOW),
                unpaired=('Genomic flank RNA', 'Opposite flank RNA'),
                label='RNA strand of the native hybrid (representative TERRA window)')
    return view


def universal_segments():
    return [Segment('Universal adapter P5 and Read 1 arm', UNIVERSAL[:-13], inferred=True),
            Segment('Universal adapter stem', UNIVERSAL[-13:-1], inferred=True),
            Segment('Universal adapter 3′ T', 'T', inferred=True)]


def index_arm_segments():
    stem, rest = INDEX19_ADAPTER[:12], INDEX19_ADAPTER[12:]
    arm = rest[:rest.index('GTGAAA')]
    tail = rest[rest.index('GTGAAA') + 7:]
    return [Segment('Index adapter stem', stem, inferred=True),
            Segment('Read 2 arm', arm, inferred=True),
            Segment('Index 19', 'GTGAAA', inferred=True, feature=SAMPLE),
            Segment('Base after the index', 'C', inferred=True),
            Segment('P7 complement arm', tail, inferred=True)]


def library_strand():
    """Original DNA strand after ligation: universal adapter, insert, dA, index adapter."""
    return [*universal_segments(), *insert_segments(), Segment('dA tail', 'A', inferred=True),
            *index_arm_segments()]


def truseq_index19_reference():
    _, _, written_index = INDEX_ROWS[-1]
    core, following = written_index.removesuffix(')').split('(')
    # Illumina TruSeq Single Indexes, Index Adapter 19.
    strand = Construct([
        Segment('TruSeq index primer landing interval', INDEX1_PRIMER, inferred=True),
        Segment('Reported IMR-90 index member', core, inferred=True, feature=SAMPLE),
        Segment('Base after the six-base index', following, inferred=True),
        Segment('Remainder of the listed TruSeq index arm', 'GATCTCGTATGCCGTCTTCTGCTTG', inferred=True),
    ], name='Illumina Index Adapter 19 reference strand')
    view = Scene.duplex(list(strand), label='Conditional TruSeq index context')
    primer = Construct([Segment('Reference Illumina Index 1 primer', INDEX1_PRIMER, inferred=True)])
    return PrimerExtension(Construct(view.strands['bottom'].segs), primer, len(INDEX1_PRIMER),
                           'Standard primer points into GTGAAA and the adjacent C on the reference. '
                           'The loaded study primer, index cycles and native adapter attachment remain open.')


@dataclass(frozen=True)
class UracilFates:
    """Qualitative selected processing class, not a yield or all-molecule prediction."""
    processed: bool=False
    heated: bool=False
    original_dna: bool=True
    rna_remnants: bool=True
    repaired_ends: bool=False
    tailed: bool=False
    adapter_ligated: bool=False
    index_interval: tuple[Segment, ...]=()

    def scene(self):
        if self.adapter_ligated and self.processed:
            sc = Scene()
            sc.strand('original', library_strand(), label='INFERRED — adapter-bearing original DNA strand')
            sc.note('original', 'The forked adapter arms are single-stranded; this strand carries '
                    'both full arms.')
            label = 'Copied dU strand cut at abasic sites'
            if self.heated:
                label += ' and fragmented by heating'
            sc.strand('copy', [Segment(label, '[copied-strand fragments]', placeholder=True)])
            sc.strand('released', [Segment('uracil released by UNG', '[free uracil]', placeholder=True)])
            return sc
        if self.adapter_ligated:
            sc = ligated_window_scene()
            if self.rna_remnants:
                sc.strand('rna', [Segment('RNA remnants; recovery unknown', '[RNA/remnants]', placeholder=True)])
            return sc
        original = insert_segments(copy=True)
        if self.tailed:
            from endprep import dA_tailed_scene, EndPreparedDuplex
            sc = dA_tailed_scene(EndPreparedDuplex(Construct(original), overhang_inferred=True),
                                 label='INFERRED — dU-marked duplex with opposed 3′ dA tails')
        elif self.repaired_ends:
            from endprep import blunt_duplex_scene
            sc = blunt_duplex_scene(Construct(original), label='INFERRED — blunt, phosphorylated duplex',
                                    five_prime_phosphates=(True, True))
        else:
            sc = Scene()
            sc.strand('top', original, label='Original genomic DNA strand')
            copy = complement_segments(original)
            sc.anneal('bottom', copy, to='top', pair=(copy[-1].name, original[0].name),
                      label='New DNA copied with dUTP (U replaces T)')
            sc.note('bottom', 'RNase H fragments of the hybrid RNA prime this copy. '
                    'The positions of residual RNA primers and every dU remain open.')
        if self.rna_remnants:
            sc.strand('rna', [Segment('RNA remnants; recovery unknown', '[RNA/remnants]', placeholder=True)])
        return sc

    def rows(self):
        return self.scene().rows()


def truseq_adapter_scene():
    """Forked TruSeq adapter: universal strand paired to the index strand over the stem."""
    sc = Scene()
    sc.strand('universal', universal_segments(), label='INFERRED — TruSeq Universal Adapter')
    index = index_arm_segments()
    sc.anneal('index adapter', index, to='universal', pair=('Index adapter stem', 'Universal adapter stem'),
              unpaired=tuple(seg.name for seg in index[1:]), mod5='P',
              label='INFERRED — TruSeq Index Adapter 19 (forked arm unpaired)')
    sc.overhang('universal', 'Universal adapter 3′ T', polarity='3-prime', owner='adapter', text='3′ T')
    return sc


def ligated_window_scene():
    """Window on the paired adapter stems around the dA/dT junctions."""
    left_stem, d_t = universal_segments()[1:]
    right_stem = Segment('Index adapter stem (opposite end)', INDEX19_ADAPTER[:12], inferred=True)
    window = Construct([left_stem, d_t, *insert_segments(copy=True),
                        Segment('dA tail', 'A', inferred=True), right_stem])
    sc = ligation_product_scene(window, 'Genomic flank', 'dA tail',
                                label='INFERRED — sealed dA/dT junctions at both adapter stems')
    sc.note('top', 'Window on the paired adapter stems. The forked universal and index arms '
                   'extend outside this view; the bottom strand is the dU copy.')
    return sc


def selected_ung_event(state):
    if state.processed:raise ValueError('Selected UNG event already recorded')
    return replace(state,processed=True)


def heat_treatment(state):
    return replace(state,heated=True)


def protocol_graph():
    g=ProtocolGraph('RDIP-seq — published directional hybrid library',authority=SOURCE)
    def inp(key,label,kind=K.CATALYST,state=None,primary=False):return g.input(key,label,kind,state=state,primary=primary)
    def op(key,x,label,kind,reagents=(),state=None,geometry=None,reason=None):
        y=g.product(key+'_out',label+' preparation',K.MOLECULAR,state=state or unknown(label))
        g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(reagents),(y,),geometry=geometry,**({'reason':reason} if reason else {}));return y
    def clean(key,x,label,*,retained_state=None):
        reagent=inp(key+'_reagents','Source extraction/cleanup reagents',K.SELECTION)
        state = retained_state or (x.state if isinstance(x.state, UracilFates) else unknown(
            'Retained nucleic-acid preparation; class purity not assumed'))
        keep=g.product(key+'_kept',label+' retained preparation',K.MOLECULAR,state=state)
        waste=g.product(key+'_waste','Actually nonretained extraction/wash fractions; composition unresolved',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(reagent,R.SELECTION)),(keep,waste));g.discard(waste,'Actual source phase transfer, wash or column separation.');return keep
    cell=inp('cells','Source IMR-90 cells; fixation/FISH/EMSA and bisulfite validation excluded',K.BIOLOGICAL,primary=True)
    lysis_pk = inp('wcna_pk', 'Proteinase K. The supplement mass and stated stock volume disagree.')
    lysis_buffer = inp('wcna_lysis_buffer', 'SDS in TE-8, overnight rocking at 37 °C', K.CONDITION)
    x = op('wcna_lysis', cell, 'Lyse cells and digest proteins in SDS', S.DEPROTEINIZATION,
           ((lysis_pk, R.CATALYST), (lysis_buffer, R.CONDITION)))
    x = clean('wcna_salt', x, 'Salt out and centrifuge. Retain the supernatant; '
              'repeat with more NaCl if the pellet is small.')
    x = clean('wcna_ethanol', x, 'Precipitate from the supernatant with cold ethanol, '
              'recover by hook, wash and resuspend in TE')
    x = clean('wcna', x, 'Phenol–chloroform extract and resuspend in TE')
    shear=inp('covaris','Covaris source five10s on/1min off cycles; main400–600bp versus SI approximately400bp',K.CONDITION)
    x=op('sonicate',x,'Sonicate whole-cell nucleic acids before capture',S.FRAGMENTATION,((shear,R.CONDITION),))
    rnase=inp('rnase_i','RNaseI,37°C1.5h')
    x=op('rnase_i_digest',x,'Source RNaseI pretreatment; cleavage products remain in mixture',S.DIGESTION,((rnase,R.CATALYST),))
    x=clean('pre_ip_cleanup',x,'Phenol-chloroform/ethanol;resuspend EB,not TE')
    control=g.product('input_control','Reserved sonicated/RNaseI-treated input;not RNaseI-untreated cells',K.MOLECULAR)
    ip=g.product('ip_aliquot','Source3µg WCNA for IP',K.MOLECULAR)
    g.react('allocate_input','Reserve input control separately from IP aliquot',S.SPLIT,((x,R.TEMPLATE),),(ip,control))
    g.mark_terminal(Terminal(control.id,Disposition.UNRESOLVED,'Source makes matched directional input library by the same downstream program;this graph expands IP library only. Not discarded or silently sequenced without preparation.'))
    antibody=inp('s96','Actual source S9.6 antibody binding partner; overnight4C, not an enzyme catalyst',K.MOLECULAR)
    x=op('bind_antibody',ip,'Incubate nucleic acids with S9.6 antibody',S.BINDING,((antibody,R.STRUCTURAL),))
    beads=inp('beads','M280 sheep anti-mouse Dynabeads;2h4°C',K.SELECTION)
    bound=g.product('bound','Magnetic retained antibody/bead-associated hybrid preparation',K.MOLECULAR,state=unknown('Bound source hybrid-containing mixture'))
    waste=g.product('ip_wash','Magnet-removed supernatant and three washes',K.WASTE)
    g.react('capture','Capture immune complexes then magnet-remove supernatant/wash3times',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,waste));g.discard(waste,'Actual source magnetic transfers;not perfect specificity/purity.')
    pk=inp('proteinase_k','100µg proteinaseK37°C2h,then60µg37°C1h')
    x=op('proteolysis',bound,'Digest antibody/protein;beads and remnants are not automatically removed',S.DIGESTION,((pk,R.CATALYST),))
    x=clean('ip_release',x,'Discard beads;phenol-chloroform supernatant;Ethachinmate/ethanol recovery into40µlEB',
            retained_state=selected_hybrid())
    synthesis_buffer = inp('second_buffer', 'Source second-strand reaction buffer', K.CONDITION)
    d_utp = inp('second_dutp', 'Source separately added dUTP', K.MOLECULAR)
    bsa = inp('second_bsa', 'Source BSA addition', K.MOLECULAR)
    rnase_h = inp('second_rnase_h', 'Source RNase H')
    polymerase = inp('second_polymerase', 'Source E. coli DNA polymerase')
    dna_ligase = inp('second_ligase', 'Source E. coli DNA ligase')
    x = op('second_strand', x, 'Copy DNA during the RNase H second-strand reaction',
           S.EXTENSION,
           ((polymerase, R.CATALYST), (rnase_h, R.CATALYST), (dna_ligase, R.CATALYST),
            (d_utp, R.NUCLEOTIDES), (bsa, R.STRUCTURAL), (synthesis_buffer, R.CONDITION)),
           state=UracilFates(),
           reason='The nuclease, polymerase and ligase act in one source reaction. RNA priming '
                  'fragments, repair extent and full nucleotide formulation remain open.')
    polish = inp('polish_mix', 'Fresh T4 DNA polymerase added after the copying reaction')
    x = op('polish', x, 'Process the copied mixture with T4 DNA polymerase', S.END_REPAIR,
           ((polish, R.CATALYST),), state=x.state,
           reason='Exact product end distributions across original and copied DNA remain open.')
    x = clean('second_cleanup', x, 'Zymo DNA Clean & Concentrator cleanup')
    repair_pol = inp('repair_polymerase', 'Fresh T4 DNA polymerase in the Fix Ends reaction')
    repair_pnk = inp('repair_pnk', 'Source T4 polynucleotide kinase')
    repair_nts = inp('repair_dntps', 'Source Fix Ends dNTP supply', K.MOLECULAR)
    repair_buffer = inp('repair_buffer', 'Source T4 DNA ligase buffer with ATP', K.CONDITION)
    x = op('end_repair', x, 'Repair and phosphorylate the recovered DNA ends', S.END_REPAIR,
           ((repair_pol, R.CATALYST), (repair_pnk, R.CATALYST), (repair_nts, R.NUCLEOTIDES),
            (repair_buffer, R.CONDITION)), state=replace(x.state, repaired_ends=True),
           reason='The buffer is named for DNA ligase. The source lists T4 DNA polymerase and '
                  'PNK as the enzymes in this reaction. Exact treated DNA ends remain open.')
    x=clean('repair_cleanup',x,'Zymo cleanup after end repair')
    tail = inp('tail_mix', 'Exonuclease-deficient Klenow fragment')
    tail_buffer = inp('tail_buffer', '10× NEB2 buffer', K.CONDITION)
    tail_nucleotide = inp('tail_nucleotide', 'Source stock printed as 1 mM ATP', K.MOLECULAR)
    x = op('a_step', x, 'INFERRED — add 3′ dA tails with exo-minus Klenow', S.TAILING,
           ((tail, R.CATALYST), (tail_buffer, R.CONDITION),
            (tail_nucleotide, R.STRUCTURAL)), state=replace(x.state, tailed=True),
           reason='The main Methods report adenosine tails; the supplement prints 1 mM ATP. '
                  'The dA-tailed duplex follows the main Methods and is drawn as inferred.')
    g.declare_reviewed_scope((tail_buffer.id, tail_nucleotide.id),
                             'Published SI1, Directional RDIP-seq library preparation, step 3')
    x=clean('tail_cleanup',x,'Zymo cleanup after source AddA step')
    adapter_view = truseq_adapter_scene()
    adapters = inp('truseq_adapters', 'TruSeq indexed adapter (Table S4 index 19 for IMR-90 RDIP)',
                   K.ADAPTER, state=adapter_view)
    ligase = inp('quick_ligase', 'Source Quick ligase')
    ligation_buffer = inp('adapter_ligation_buffer', 'Source 2× ligation buffer', K.CONDITION)
    tailed = x.state.scene()
    donor = adapter_view.overhangs[0]
    geom = AdapterLigationGeometry.known(
        'cohesive', tailed, adapter_view,
        statement='The TruSeq Universal Adapter carries a 3′ T overhang that pairs with each 3′ dA '
                  'tail; the index adapter strand is 5′-phosphorylated. Adapter bases are from '
                  'Illumina’s TruSeq single-index reference for the Table S4 member (inferred).',
        contact_pairs=tuple((donor, end) for end in tailed.overhangs))
    x=op('adapter_ligation',x,'INFERRED — ligate TruSeq indexed adapters to both dA tails',S.LIGATION,((adapters,R.STRUCTURAL),(ligase,R.CATALYST),
          (ligation_buffer,R.CONDITION)),state=replace(x.state,adapter_ligated=True),geometry=geom)
    x=clean('ligation_cleanup',x,'Zymo cleanup after adapter ligation')
    f=g.input('forward','Forward PCR primer at the P5 end (inferred P5 order)',K.OLIGO,state=Construct([Segment('P5 primer',P5,inferred=True)]),inferred=True)
    r=g.input('reverse','Reverse PCR primer at the P7 end (inferred P7 order)',K.OLIGO,state=Construct([Segment('P7 primer',P7,inferred=True)]),inferred=True)
    ung=inp('ung_enzyme','UNG37°C15min')
    ungstate=selected_ung_event(x.state)
    nucleotides = inp('pcr_dntps', '1 µL dNTP mix added before UNG incubation', K.MOLECULAR)
    buffer = inp('pcr_hf_buffer', '10 µL 5× HF buffer added before UNG and retained through PCR', K.CONDITION)
    water = inp('ung_dilution_water', '14 µL water added to the pre-UNG reaction', K.CONDITION)
    pcr_components = ((f, R.STRUCTURAL), (r, R.STRUCTURAL),
                      (nucleotides, R.STRUCTURAL), (buffer, R.CONDITION),
                      (water, R.CONDITION))
    ung_source = 'Published SI1, strand-specific library construction, step 5'
    def carry_components(prefix, components):
        return tuple(
            (g.product(prefix + material.id, material.label, material.kind,
                       state=material.state, source=ung_source), role)
            for material, role in components
        )

    post_ung = carry_components('post_ung_', pcr_components)
    digested = g.product('ung_out', 'Post-UNG mixture with the eligible DNA and cleavage products',
                         K.MOLECULAR, state=ungstate)
    g.react('ung', 'INFERRED eligible strand — UNG excises uracil; AP and RNA-remnant classes remain',
            S.DIGESTION, ((x, R.TEMPLATE), (ung, R.CATALYST), *pcr_components),
            (digested, *(material for material, _ in post_ung)), source=ung_source)
    g.declare_reviewed_scope((nucleotides.id, buffer.id, water.id), ung_source)
    heat = inp('heat', '98 °C for 10 min', K.CONDITION)
    carried_pcr_components = carry_components('heated_', post_ung)
    x = g.product('ung_heat_out', 'Heated post-UNG preparation with the carried PCR components',
                  K.MOLECULAR, state=heat_treatment(ungstate).scene(),
                  chemical_state=heat_treatment(ungstate))
    g.react('ung_heat', 'INFERRED eligible strand — heat the post-UNG mixture',
            S.THERMAL_TREATMENT, ((digested, R.TEMPLATE), (heat, R.CONDITION), *post_ung),
            (x, *(material for material, _ in carried_pcr_components)), source=ung_source)
    pol=inp('phusion','0.5 µL Phusion HF added after the UNG heat step')
    program = g.input('library_pcr_program',
                      '98 °C for 2 min; 18 cycles of 98 °C for 30 s, 60 °C for 30 s and '
                      '72 °C for 15 s; 72 °C for 10 min, then 4 °C hold',
                      K.CONDITION, source=ung_source)
    g.declare_reviewed_scope((program.id,), ung_source)
    template = x.state
    reverse_id = 'heated_post_ung_reverse'
    library_view = Scene.duplex(library_strand(), label='INFERRED — directional TruSeq library duplex',
                                unpaired=tuple(seg.name + "'" for seg in library_strand() if seg.is_role_token()))
    x=op('pcr',x,'Amplify the adapter-bearing original strand',S.PCR,
         ((pol,R.CATALYST), (program,R.CONDITION), *carried_pcr_components),state=library_view,
         geometry=StrandPCRGeometry(
             template, (PCRStrandContact('original', reverse_id, g.materials[reverse_id].state, len(P7)),),
             'The P7-end primer copies the surviving original strand from its index-adapter end; '
             'the P5-end primer then copies that daughter. The dU copy cannot serve as a template '
             'after UNG, so Read 1 starts in the original DNA strand. Primer orders are inferred: '
             'the supplement names forward and reverse primers without sequences.'))
    recovered_view = library_view
    x=clean('final_cleanup',x,'Immediate Zymo final-library cleanup and recovery of 12 µL eluate',
            retained_state=recovered_view)
    # Exact source12ul final eluate allocations; assay fractions never return.
    q=g.product('qubit_aliquot','Source1ul final eluate for Qubit',K.QC,state=x.state)
    b=g.product('bioanalyzer_aliquot','Source1ul final eluate for Bioanalyzer',K.QC,state=x.state)
    seqstock=g.product('sequencing_stock','Source10ul final eluate reserved for sequencing contribution',K.MOLECULAR,state=x.state)
    g.react('final_allocations','Allocate source12ul eluate:1ulQubit/1ulBioanalyzer/10ulsequencing',S.SPLIT,((x,R.TEMPLATE),),(q,b,seqstock),changes_molecule=False)
    for sample, instrument_name, result_label in (
        (q, 'Qubit fluorometer', 'Final-library concentration measurement'),
        (b, 'Bioanalyzer High Sensitivity DNA chip', 'Final-library size distribution'),
    ):
        instrument = inp(sample.id+'_instrument', instrument_name, K.CONDITION)
        result = g.product(sample.id+'_result', result_label, K.QC)
        g.react(sample.id+'_assay', 'Measure '+result_label.lower(), S.GENERIC,
                ((sample, R.TEMPLATE), (instrument, R.CONDITION)), (result,),
                changes_molecule=False, source=SOURCE)
        g.mark_terminal(Terminal(result.id, Disposition.QC, 'Independent analytical result.'))
        g.declare_reviewed_scope((instrument.id, sample.id+'_assay'), SOURCE)
    load=g.product('loading_aliquot','Selected loading contribution from source10ul sequencing stock; amount/pool membership unassigned',K.MOLECULAR,state=x.state)
    rest=g.product('sequencing_remainder','Untransferred sequencing stock; amount unassigned',K.MOLECULAR,state=x.state)
    g.react('loading_selection','Select actual sequencing contribution; do not consume full stock by default',S.SPLIT,((seqstock,R.TEMPLATE),),(load,rest),changes_molecule=False)
    g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferred sequencing stock, not silently disposed.'))
    other_libraries = inp('multiplex_partners', 'Other indexed library contributions in the study pool',
                          K.LIBRARY)
    library = g.product('library', 'Multiplexed library pool containing the selected IMR-90 RDIP contribution',
                        K.LIBRARY, state=load.state)
    g.react('library_handoff', 'Combine separately indexed libraries for HiSeq acquisition', S.POOL,
            ((load, R.TEMPLATE), (other_libraries, R.TEMPLATE)), (library,),
            changes_molecule=False, source=SOURCE)
    g.sequence(library, SequencingPlan(
        library=Construct(library_strand(), name='Directional RDIP TruSeq library'),
        primers=tuple(sp.TRUSEQ[key] for key in ('R1', 'I1', 'R2')),
        acquired_roles=('Read 1', 'Read 2'), unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        deposited_reads=(DepositedReadLayout(
            'SRR2028291', (('Read 1', 101), ('Read 2', 101)),
            'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR2028291&rettype=full&retmode=xml',
        ),),
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='The Methods and GEO report HiSeq 2500 PE150. NCBI run SRR2028291 '
                   'archives two 101-base reads from the selected GSM1687554 deposit. '
                   'Index-read cycles are not reported; the pooled libraries were separated by '
                   'their Table S4 adapter indices.'))
    g.annotate(SourceDiscrepancy(
        'library_handoff', 'Reported and archived read lengths differ',
        (SourceClaim('Published directional RDIP Methods and GEO GSM1687554', '150 bases per mate'),
         SourceClaim('NCBI SRA run XML SRR2028291, Statistics/Read', '101 archived bases per mate')),
        'Record the two archived mate lengths and preserve the reported sequencing setup.',
        'The Methods describe acquisition. The archive reports uniform submitted read lengths.',
        'The source records do not explain where the lengths diverged.'))
    g.annotate(SourceDiscrepancy('a_step','Printed adenylation reagent', (SourceClaim('SI1 AddAoverhang step,pp22–23','Heading says AddAoverhangs;reagent prints1mMATP5µl.'),SourceClaim('Main directional RDIP Methods206','Reports adenosine tails before adapter ligation.'),SourceClaim('NEB exo-minus Klenow A-tailing protocol','Uses dATP for a DNA 3′ dA tail.')), 'Keep operational handoff unresolved;do not change ATP to dATP.', 'Published reagent does not specify dATP despite the stated DNA-tail outcome.', 'Actual nucleotide formulation and exact product ends remain unassembled.'))
    # Literal source input/operation inventory; no coverage from graph calls.
    g.declare_reviewed_scope(('cells','wcna_pk','wcna_lysis_buffer','wcna_lysis','wcna_salt_reagents','wcna_salt',
                              'wcna_ethanol_reagents','wcna_ethanol','wcna_reagents','wcna','covaris','sonicate','rnase_i','rnase_i_digest','pre_ip_cleanup_reagents','pre_ip_cleanup','allocate_input','s96','bind_antibody','beads','capture','proteinase_k','proteolysis','ip_release_reagents','ip_release','second_buffer','second_dutp','second_bsa','second_rnase_h','second_polymerase','second_ligase','second_strand','polish_mix','polish','second_cleanup_reagents','second_cleanup','repair_polymerase','repair_pnk','repair_dntps','repair_buffer','end_repair','repair_cleanup_reagents','repair_cleanup','tail_mix','a_step','tail_cleanup_reagents','tail_cleanup','truseq_adapters','quick_ligase','adapter_ligation_buffer','adapter_ligation','ligation_cleanup_reagents','ligation_cleanup','forward','reverse','ung_enzyme','ung','heat','ung_heat','phusion','pcr','final_cleanup_reagents','final_cleanup','final_allocations','loading_selection','multiplex_partners','library_handoff','library'),SOURCE)
    g.annotate(SourceDiscrepancy(
        'pcr', 'Where the sample index is added',
        (SourceClaim('Main Methods, Directional RDIP-seq (PMC4647656)',
                     'Illumina TruSeq strand-specific adaptors ligated; barcoded PCR primers amplify the library.'),
         SourceClaim('Additional file 2, Table S4',
                     'TruSeq Illumina indexed adaptors with index numbers 5, 6, 12 and 19 per sample.'),
         SourceClaim('Additional file 1, step 5', 'Forward and reverse PCR primers named without sequences.')),
        'The model puts the Table S4 index in the ligated TruSeq index adapter and uses outer P5/P7 '
        'primers that leave the adapter-built ends unchanged.',
        'Table S4 names the indexed adapters for each sample; no primer barcode is printed.',
        'If the PCR primers carried a further barcode, the index position would differ from the drawing.'))
    g.add_source_item(SourceItem(
        'unreviewed_geometry', 'TruSeq adapter, UNG and read geometry',
        'Additional file 1 names TruSeq adapters, UNG treatment and forward/reverse primers; Table S4 '
        'assigns TruSeq index numbers. Illumina’s TruSeq single-index reference prints the Universal '
        'Adapter and Index Adapter 19 used for the drawn IMR-90 RDIP library.'))
    g.cover_source_item(SourceCoverage('unreviewed_geometry', 'modelled', 'library'))
    return g.require_publishable()


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import (assemble_page, deposited_read_layouts, SequencingReadout,
                                SourceRead, WorkflowSection)

    graph = protocol_graph()
    acquisition = graph.sequencing['library']
    states = graph.materials

    def rows(key):
        state = states[key].state
        return state.rows() if hasattr(state, 'rows') else state

    route = Workflow(MolecularState('Recovered RNA:DNA hybrid (representative TERRA R-loop)',
                                   tuple(rows('ip_release_kept'))), track_graph=False)
    for title, key, note in (
        ('Copy DNA after RNase H nicks the hybrid RNA', 'second_strand_out',
         'RNA fragments prime a new DNA strand that incorporates dUTP, so U marks the strand '
         'that replaced the RNA.'),
        ('INFERRED — blunt and phosphorylate the duplex ends', 'end_repair_out',
         'T4 DNA polymerase and PNK leave blunt, 5′-phosphorylated ends.'),
        ('INFERRED — add a 3′ dA to each end', 'a_step_out',
         'The main Methods report adenosine tails; the supplement prints ATP (see discrepancies).'),
        ('INFERRED — ligate the TruSeq indexed adapters', 'adapter_ligation_out',
         'The Universal Adapter 3′ T pairs with each dA; both strands now carry the forked adapter.'),
        ('Excise uracil from the copied strand', 'ung_heat_out',
         'UNG and heating destroy the dU strand. Only the original DNA strand remains a PCR template.'),
        ('Amplify the original strand into the directional library', 'library',
         'Outer P5/P7 primers copy the surviving strand; Read 1 therefore starts in the original DNA strand.'),
    ):
        route.react(title, rows(key), name=states[key].label, note=note)
    reads = (SourceRead('Read 1', '150 reported / 101 deposited',
                        'Original DNA strand of the hybrid (complement of the RNA)', 'include'),
             SourceRead('Read 2', '150 reported / 101 deposited',
                        'Same fragment from the other end; mate orientation assigns the RNA strand', 'include'))
    return assemble_page(graph, (
        head('RDIP-seq'),
        '<main class="wrap" data-protocol-complete="true"><h1>RDIP-seq</h1>'
        '<p>The S9.6 antibody captures RNA:DNA hybrids from sonicated, RNase I-treated nucleic acid. '
        'A dUTP second strand replaces the RNA, so after UNG only the original DNA strand is '
        'sequenced from Read 1, which reveals which strand carried the RNA. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>'
        '<p><a href="https://doi.org/10.1186/s13072-015-0040-6">Nadel et al. 2015</a></p>',
        info('The telomeric window is a representative hybrid (TERRA R-loop enrichment, Results). '
             'TruSeq adapter and index bases are INFERRED from Illumina’s single-index reference '
             'for the Table S4 member of the IMR-90 RDIP library; PCR primer orders are not printed.'),
        AnnotationSlot.INTRO,
        '<h2>Retained molecular route</h2>',
        workflow_panel(route),
        SequencingReadout('library', caption='INFERRED — directional TruSeq library (IMR-90 RDIP, index 19).',
                          note=acquisition.limitation, reads=reads),
        '<details><summary>Archived read layout</summary>', deposited_read_layouts(acquisition), '</details>',
        '<details><summary>Adapter stock and index reference</summary>',
        panel(truseq_adapter_scene().rows(), caption='TruSeq Universal Adapter and Index Adapter 19 (Illumina reference).'),
        '</details>',
        '<details><summary>Source wording and reagent discrepancies</summary>',
        info('The published supplement gives 200 ng/mL for sonication and 100 µL at 20 µg in '
             'the RNase I entry. It gives 0.5 mg proteinase K in one lysis description and '
             '2.5 µL at 20 mg/mL in another. The paper calls Table S4 adapter '
             'sequences, while the workbook provides index windows only.'),
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Full hybrid capture and directional library preparation</summary>',
        WorkflowSection('Hybrid capture and library preparation'),
        '</details><p class="research-notes"><a href="01_rdip.html">Research notes</a></p></main>',
    ))



def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();initial=UracilFates();processed=selected_ung_event(initial);heated=heat_treatment(processed)
    c('Selected UNG processing preserves originalDNA and RNA-remnant classes',(processed.original_dna,processed.rna_remnants),(True,True))
    c('Heating records treatment without purifying or reverting AP processing',(heated.processed,heated.original_dna,heated.rna_remnants),(True,True,True))
    try:selected_ung_event(processed);bad=False
    except ValueError:bad=True
    c('Selected processing event cannot be silently duplicated',bad,True)
    g=protocol_graph();c('Physical postligation cleanup precedes UNG',g.steps['ung'].inputs[0].material,'ligation_cleanup_kept')
    c('RNase H copying pairs new dU DNA to the native DNA and separates RNA remnants',
      tuple(g.materials['second_strand_out'].state.scene().strands[strand].partner
            for strand in ('bottom', 'rna')), ('top', None))
    c('copied strand carries U opposite the telomeric C-strand window',
      'UUAGGGUUAGGG' in ''.join(seg.top for seg in g.materials['second_strand_out'].state.scene().strands['bottom'].segs), True)
    lib = g.sequencing['library'].library.top()
    c('library begins with the TruSeq Universal Adapter and ends with Index Adapter 19',
      (lib.startswith(TRUSEQ_P5_FULL), lib.endswith('A' + INDEX19_ADAPTER)), (True, True))
    c('Read 1 enters the original (C-rich) DNA strand after the universal adapter',
      sp.locate(g.sequencing['library'].library, sp.TRUSEQ['R1']).reads_from, 'Genomic flank')
    adapters = sources_root() / 'rdip-seq__10.1186+s13072-015-0040-6' / 'illumina_SingleIndexes.htm.txt'
    if adapters.exists():
        text = adapters.read_text()
        c('Illumina reference prints the Universal Adapter and Index Adapter 19',
          (TRUSEQ_P5_FULL in text, INDEX19_ADAPTER in text), (True, True))
    else:
        c.skip('Illumina single-index reference', f'missing {adapters}')
    c('The conditional TruSeq reference begins the index read after the primer footprint',
      truseq_index19_reference().product().top()[len(INDEX1_PRIMER):][:7], 'GTGAAAC')
    c('No automatic disposal at UNG output',g.steps['ung_heat'].inputs[0].material,'ung_out')
    c('PCR receives the heated mixture contributions rather than fresh stock',
      tuple(port.material for port in g.steps['pcr'].inputs[3:]),
      tuple(g.steps['ung_heat'].outputs[1:]))
    c('Native hybrid copying is not imported ordinary first-strandRT',any(s.kind==S.REVERSE_TRANSCRIPTION for s in g.steps.values()),False)
    c('Only selected sequencing contribution reaches handoff',g.steps['library_handoff'].inputs[0].material,'loading_aliquot')
    c('Analytical aliquots never reenter library workflow',any(i.material in ('qubit_aliquot','bioanalyzer_aliquot') for step in g.steps.values() if not step.id.endswith('_assay') for i in step.inputs),False)
    c('TruSeq geometry obligation is covered by the modelled library','unreviewed_geometry' in g.source_coverage,True)
    folder=sources_root()/'rdip-seq__10.1186+s13072-015-0040-6'
    tables=folder/'s13072-015-0040-6_supp_13072_2015_40_MOESM2_ESM.xlsx.txt'
    if tables.exists():
        block=tables.read_text().split('## sheet Table S4\n',1)[1].split('## sheet Table S5',1)[0]
        for name,num,raw in INDEX_ROWS:c('SourceTableS4 exact printed member '+name,(name+'\t'+str(num)+'\t'+raw) in block,True)
    else:c.skip('Original published Table S4', f'Missing source workbook text: {tables}')
    c.report()
