"""Published RDIP source scope; native hybrid and directional-copy limits stay local."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, panel
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SourceItem, SourceClaim, SourceDiscrepancy, DepositedReadLayout,
                            SequencingPlan, Terminal, Disposition)
from adapter_ligation import AdapterLigationGeometry
from illumina import INDEX1_PRIMER
from pcr import PCRGeometry, PrimerExtension
from protocol_model import role
from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info

PAGE_FILE='rdip.html'
SOURCE='Nadel et al.2015,10.1186/s13072-015-0040-6; published main Methods202–216; SI1pp19–24; SI2TableS4'
SAMPLE=feature('rdip.sample','sample_index','whitelist',whitelist='Published SI2 TableS4',note='Published TableS4 prints six fixed bases plus a parenthesized seventh. Physical placement/acquired cycle count unassigned.')
INDEX_ROWS=(('IMR-90 Input',5,'ACAGTG(A)'),('HEK 293T Input',6,'GCCAAT(A)'),('HEK 293T RDIP',12,'CTTGTA(A)'),('IMR-90 RDIP',19,'GTGAAA(C)'))


def unknown(label):
    sc=Scene();sc.strand('population',[Segment(label,'[source population; positions and ends unassigned]',placeholder=True)]);return sc


def selected_hybrid():
    view = Scene()
    reference = Segment('Native genomic DNA interval', 'XXXXXXXX', placeholder=True)
    partner = Segment('Hybridized original RNA interval', 'XXXXXXXX', placeholder=True)
    view.strand('genomic DNA', [reference], label='Selected native genomic DNA')
    view.anneal('source RNA', [partner], to='genomic DNA', pair=(partner.name, reference.name),
                label='Selected RNA strand in the native hybrid')
    view.note('source RNA', 'The native sequence and the hybrid’s ends remain open.')
    return view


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
    adapter_ligated: bool=False
    index_interval: tuple[Segment, ...]=()

    def scene(self):
        sc=Scene()
        repaired = self.repaired_ends and not self.adapter_ligated and not self.processed
        if self.original_dna:
            if self.adapter_ligated:
                sc.strand("original", [
                    role("adapter-derived end", inferred=True),
                    Segment('Original genomic DNA', 'XXXXXXXX', placeholder=True),
                    role("opposite adapter-derived end", inferred=True),
                ], label="Inferred adapter-bearing original DNA strand")
            else:
                sc.strand('original', [Segment('Original genomic DNA', 'XXXXXXXX', placeholder=True)],
                          label='Selected original DNA interval', mod5='P' if repaired else '')

        if self.original_dna and not self.processed:
            daughter = Segment('New DNA copied using dUTP', 'XXXXXXXX', placeholder=True)
            sc.anneal('copy', [daughter], to='original',
                      pair=(daughter.name, 'Original genomic DNA'), label='Newly copied DNA',
                      mod5='P' if repaired else '')
            sc.note('copy', 'RNase H makes RNA fragments that can prime DNA synthesis. '
                    'The positions of RNA–DNA joins and incorporated deoxyuridines remain open.')
            if repaired:
                sc.note('original', 'INFERRED — the fully end-repaired duplex has blunt, '
                        '5′-phosphorylated ends. Extent of processing is unresolved.')
        else:
            label = 'Copied DNA with processed AP sites and possible residual uracil'
            if self.heated:
                label += '; heat-derived strand and fragment distribution unassigned'
            sc.strand('copy', [Segment(label, '[copied DNA or products]', placeholder=True)])
        if self.rna_remnants:sc.strand('rna',[Segment('source RNA/cleavage remnants; recovery unknown','[RNA/remnants]',placeholder=True)])
        if self.index_interval:
            sc.strand('reported index context', self.index_interval,
                      label='Separate view of the reported index in this preparation')
        if self.processed:sc.strand('released',[Segment('uracil nucleobases released by UNG; still in reaction','[free uracil]',placeholder=True)])
        return sc

    def rows(self):
        return self.scene().rows()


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
    x = op('a_step', x, 'Source Add A operation at 37 °C. Terminal DNA state unresolved.',
           S.MAGIC, ((tail, R.CATALYST), (tail_buffer, R.CONDITION),
                     (tail_nucleotide, R.STRUCTURAL)), state=replace(x.state, repaired_ends=False),
           reason='The printed ATP stock leaves the proposed DNA dA product unresolved.')
    g.declare_reviewed_scope((tail_buffer.id, tail_nucleotide.id),
                             'Published SI1, Directional RDIP-seq library preparation, step 3')
    x=clean('tail_cleanup',x,'Zymo cleanup after source AddA step')
    index_state = Scene()
    sample, number, written_index = INDEX_ROWS[-1]
    core, following = written_index.removesuffix(')').split('(')
    index_state.strand(
        "index_component", [Segment("Table S4 index interval", core, feature=SAMPLE),
                            Segment("Table S4 parenthesized base", following)],
        label=f"Reported {sample}, adapter index {number}")
    index_state.note(
        "index_component", "The matching TruSeq reference puts the parenthesized "
        "base immediately after the six-base index. The whole study adapter and "
        "physical index cycles remain unassigned.")
    adapters=inp('truseq_adapters','Historical TruSeq indexed adapters;complete polymers/ends unassembled',K.ADAPTER,state=index_state)
    ligase = inp('quick_ligase', 'Source Quick ligase')
    ligation_buffer = inp('adapter_ligation_buffer', 'Source 2× ligation buffer', K.CONDITION)
    geom = AdapterLigationGeometry.unavailable(
        'Directional RDIP-seq preparation step 3 prints ATP for Add A. Step 4 explicitly '
        'takes 10 µL of the recovered step 3 preparation for ligation. '
        'The actual terminal base, historical adapter strands and junction remain unresolved.',
        x.state.scene(), adapters.state)
    x=op('adapter_ligation',x,'Ligate indexed adapters to the 10 µL aliquot of the recovered Add A preparation',S.LIGATION,((adapters,R.STRUCTURAL),(ligase,R.CATALYST),
          (ligation_buffer,R.CONDITION)),state=replace(x.state,adapter_ligated=True,
                        index_interval=index_state.strands['index_component'].segs),geometry=geom)
    x=clean('ligation_cleanup',x,'Zymo cleanup after adapter ligation')
    f=inp('forward','1.75 µL of 10 µM forward PCR primer; order unresolved',K.OLIGO)
    r=inp('reverse','1.75 µL of 10 µM reverse PCR primer; order unresolved',K.OLIGO)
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
                  K.MOLECULAR, state=heat_treatment(ungstate))
    g.react('ung_heat', 'INFERRED eligible strand — heat the post-UNG mixture',
            S.THERMAL_TREATMENT, ((digested, R.TEMPLATE), (heat, R.CONDITION), *post_ung),
            (x, *(material for material, _ in carried_pcr_components)), source=ung_source)
    pol=inp('phusion','0.5 µL Phusion HF added after the UNG heat step')
    program = g.input('library_pcr_program',
                      '98 °C for 2 min; 18 cycles of 98 °C for 30 s, 60 °C for 30 s and '
                      '72 °C for 15 s; 72 °C for 10 min, then 4 °C hold',
                      K.CONDITION, source=ung_source)
    g.declare_reviewed_scope((program.id,), ung_source)
    original = x.state.scene().strands['original']
    interior = replace(original.segs[1], name='Copy of '+original.segs[1].name,
                       top='X' * 24, placeholder=True)
    copied = Scene.duplex(
        [interior],
        label='Representative duplex interior after directional library amplification',
    )
    copied.strand('retained original template', original.segs,
                  label='INFERRED — original DNA carried into the directional PCR mixture')
    copied.strand('assigned index interval', x.state.index_interval,
                  label='Separate view of the source IMR-90 RDIP adapter index')
    copied.note('top', 'This view preserves the copied duplex and the reported index interval. '
                'Their exact position relative to the primers and companion template fates remain open.')
    x=op('pcr',x,'Source18cycle library PCR;strand survival/recovery not predicted',S.PCR,
         ((pol,R.CATALYST), (program,R.CONDITION), *carried_pcr_components),state=copied,geometry=PCRGeometry.unavailable(
        x.state,
        reason="The representative post-UNG substrate retains an eligible adapter-bearing original DNA strand "
               "and separate products of uracil excision and heating. The reported adapter index interval "
               "does not establish the flanking adapter sequence, which strand bears either contact, or either 3′ primer footprint. Primer, "
               "nucleotide, buffer and water inputs are carried from the "
               "pre-UNG mixture; Phusion is added after heating."))
    recovered_view = Scene.duplex([interior], label='Selected amplified library duplex interval')
    recovered_view.strand('assigned index interval', copied.strands['assigned index interval'].segs,
                          label='Same source index role; location within the native library remains open')
    recovered_view.note('top', 'The selection illustrates a recovered amplified duplex. '
                             'Recovery or exclusion of the original strands is unassigned.')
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
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        deposited_reads=(DepositedReadLayout(
            'SRR2028291', (('Read 1', 101), ('Read 2', 101)),
            'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR2028291&rettype=full&retmode=xml',
        ),),
        read_uses={'Read 1': 'Map as a pair and compare immunoprecipitated DNA with matched input',
                   'Read 2': 'Use the mapped mate orientation to identify the original RNA strand'},
        limitation='The Methods and GEO report HiSeq 2500 PE150. NCBI run SRR2028291 '
                   'archives two 101-base reads from the selected GSM1687554 deposit. '
                   'The original instrument mask, loaded primer sites and index cycles remain open.'))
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
    g.add_source_item(SourceItem(
        'unreviewed_geometry', 'Native Shared Facility adapter, UNG and read geometry',
        'Additional file 1 identifies the recovered adapter-ligated eluate and separately '
        'supplied forward and reverse stocks. Table S4 assigns study index members to '
        'the printed RDIP and input sample groups. The terminal parenthetical base in '
        'each row does not establish a physical read cycle. Exact adapter arms, both primer '
        'orders, the occupied nicked product and acquisition contacts remain open. '
        'Reference 49 establishes directionality using different Illumina kit families.'))
    return g


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import deposited_read_layouts, render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    acquisition = graph.sequencing['library']
    states = graph.materials
    reference = truseq_index19_reference()
    route = Workflow(MolecularState('Recovered selected IMR-90 RNA:DNA hybrid',
                                   tuple(states['ip_release_kept'].state.rows())), track_graph=False)
    route.react('Copy DNA after RNase H nicks the hybrid RNA', states['second_strand_out'].state.rows(),
                name='Selected DNA duplex with a deoxyuridine-marked copied strand')
    route.react('INFERRED — blunt and phosphorylate the copied duplex ends',
                states['end_repair_out'].state.rows(), name='Representative fully end-repaired duplex')
    route.react('Ligate the indexed adapters after the reported adenylation step',
                states['adapter_ligation_out'].state.rows(), name='Selected adapter-ligated DNA',
                note='The supplement’s printed adenylation reagent leaves the exact DNA tails and '
                     'ligation register open.')
    route.react('Excise uracil and heat the copied products', states['ung_heat_out'].state.rows(),
                name='Eligible original DNA and separate products of uracil processing')
    route.react('Amplify the eligible DNA and recover the IMR-90 library contribution',
                states['library'].state.rows(), name='Selected library contribution for the pooled run')
    return '\n'.join((
        head('RDIP-seq — source-limited model'),
        '<main class="wrap"><h1>RDIP-seq</h1><p><a href="01_rdip.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', '150 reported / 101 deposited',
                      'Genomic mate for locating the immunoprecipitated fragment', 'include'),
            read_spec('Read 2', '150 reported / 101 deposited',
                      'Mapped orientation identifies the original hybrid RNA strand', 'include'),
        ), acquisition.limitation),
        deposited_read_layouts(acquisition),
        panel(states['library'].state.rows(), caption='Recovered directional library. The reported '
              'IMR-90 index is shown separately because its study-specific flanks remain open.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>Retained molecular route</h2>',
        workflow_panel(route),
        '<details><summary>Full hybrid capture and directional library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        '<details><summary>Inferred TruSeq reference for the IMR-90 index</summary>',
        panel(reference.rows(), caption=reference.statement), '</details>',
        '<details><summary>Source wording and reagent discrepancies</summary>',
        info('The published supplement gives 200 ng/mL for sonication and 100 µL at 20 µg in '
             'the RNase I entry. It gives 0.5 mg proteinase K in one lysis description and '
             '2.5 µL at 20 mg/mL in another. The paper calls Table S4 adapter '
             'sequences, while the workbook provides index windows only. The paper describes a '
             'dUTP-containing RNA strand. The model distinguishes newly copied DNA from the '
             'original RNA and preserves the printed reagent values.'), '</details>',
        '</main>',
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
    c('RNase H copying pairs new DNA to the native DNA and separates RNA remnants',
      tuple(g.materials['second_strand_out'].state.scene().strands[strand].partner
            for strand in ('copy', 'rna')), ('original', None))
    c('The conditional TruSeq reference begins the index read after the primer footprint',
      truseq_index19_reference().product().top()[len(INDEX1_PRIMER):][:7], 'GTGAAAC')
    c('No automatic disposal at UNG output',g.steps['ung_heat'].inputs[0].material,'ung_out')
    c('PCR receives the heated mixture contributions rather than fresh stock',
      tuple(port.material for port in g.steps['pcr'].inputs[2:]),
      ('library_pcr_program', *g.steps['ung_heat'].outputs[1:]))
    c('Native hybrid copying is not imported ordinary first-strandRT',any(s.kind==S.REVERSE_TRANSCRIPTION for s in g.steps.values()),False)
    c('Only selected sequencing contribution reaches handoff',g.steps['library_handoff'].inputs[0].material,'loading_aliquot')
    c('Analytical aliquots never reenter library workflow',any(i.material in ('qubit_aliquot','bioanalyzer_aliquot') for step in g.steps.values() if not step.id.endswith('_assay') for i in step.inputs),False)
    c('Original historical geometry obligation remains uncovered','unreviewed_geometry' in g.source_coverage,False)
    folder=sources_root()/'rdip-seq__10.1186+s13072-015-0040-6'
    tables=folder/'s13072-015-0040-6_supp_13072_2015_40_MOESM2_ESM.xlsx.txt'
    if tables.exists():
        block=tables.read_text().split('## sheet Table S4\n',1)[1].split('## sheet Table S5',1)[0]
        for name,num,raw in INDEX_ROWS:c('SourceTableS4 exact printed member '+name,(name+'\t'+str(num)+'\t'+raw) in block,True)
    else:c.skip('Original published Table S4', f'Missing source workbook text: {tables}')
    c.report()
