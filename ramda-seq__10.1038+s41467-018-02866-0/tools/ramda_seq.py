"""Published standard plate RamDA-seq; source-owned reactions and kit boundaries."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from protocol_model import role
from illumina import P5, P7
from nextera import ADAPTOR_S5, ADAPTOR_S7, ME, ME_RC, S5, S7
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DetailView, Disposition, Terminal, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind)
import seqprimers as sp

TITLE="RamDA-seq — single-cell full-length total RNA"
NOTES="01_ramda-seq.html"
SOURCE='Hayashi et al., <a href="https://doi.org/10.1038/s41467-018-02866-0">Nature Communications (2018)</a>, published Methods standard plate preparation, Supplementary Note1 and Supplementary Data3.'
SUMMARY="Not-so-random and oligo(dT) primers initiate a coupled RT/nicking/displacement reaction. Second-strand synthesis, bead recovery and scaled Nextera XT preparation produce the standard plate library."
CAVEAT="This graph selects the original standard plate method with 13 library PCR cycles. Inferred panels show selected compatible RNA primer contacts and one filled Nextera XT fragment with different adapter arms. Native transcript sites, the full tagmented population, and sample index assignments remain open. Oligonucleotide sequences © 2016 Illumina, Inc. All rights reserved."
FIRST_NSR_1="AAAGCA"
SECOND_NSR_2 = "CCGGTT"
NSR_POOL_SIZE = 408
XT_SOURCE = "Illumina Nextera XT guide 15031942 v03, pp. 12–13, 21; Adapter Sequences 1000000002694 v01, Nextera Transposase Adapters"
XT_MOSAIC_END = Segment("Nextera XT mosaic end", ME, inferred=True)
I5 = feature("ramda_xt_i5", "sample_index", "fixed", note="Per-well Nextera XT i5 member not printed by Hayashi et al.")
I7 = feature("ramda_xt_i7", "sample_index", "fixed", note="Per-well Nextera XT i7 member not printed by Hayashi et al.")
XT_S5 = Segment("Nextera XT S5 arm", S5, inferred=True)
XT_S7 = Segment("Nextera XT S7 arm", S7, inferred=True)
XT_I5_PRIMER = Construct([
    Segment("P5", P5, inferred=True),
    Segment("Symbolic i5", "N" * 8, placeholder=True, inferred=True, feature=I5),
    XT_S5,
], name="Nextera XT i5 primer family")
XT_I7_PRIMER = Construct([
    Segment("P7", P7, inferred=True),
    Segment("Symbolic i7", "N" * 8, placeholder=True, inferred=True, feature=I7),
    XT_S7,
], name="Nextera XT i7 primer family")
XT_INSERT = Segment("RamDA cDNA fragment", "X" * 16, placeholder=True)
XT_FILLED = [
    XT_S5, XT_MOSAIC_END, XT_INSERT, *complement_segments([XT_S7, XT_MOSAIC_END]),
]
FINAL_LIBRARY = Construct([
    *XT_I5_PRIMER.segments, XT_MOSAIC_END, XT_INSERT,
    *complement_segments([*XT_I7_PRIMER.segments, XT_MOSAIC_END]),
], name="Representative standard plate RamDA library with different XT arms")
# Standard Nextera index-read primers (NextSeq reverse-complement i5 workflow), inferred;
# their sites are checked on the library, but the source reports no index-read cycles.
SEQ_PRIMERS=(sp.NEXTERA["R1"], sp.NEXTERA["I1"], sp.NEXTERA["I2"])
FINAL_CAPTION="INFERRED — one RamDA cDNA fragment with different Nextera XT arms; the per-well i5/i7 members are not printed, so index windows stay symbolic."
SEQUENCING_ENDING = ("The standard plate pool was sequenced on NextSeq 500 using a 76-cycle single read. "
                     "The inferred standard Nextera XT Read 1 entry follows the S5-side adapter into cDNA on the selected example. Hayashi et al. report only the 76-cycle read; they do not report index-read cycles or the Nextera XT index members used per well.")
READ_SPECS = (sp.read_spec("Read 1", 76, "cDNA fragment after the S5-side adapter in the inferred kit example", "include"),)
READ_SPECS_NOTE = ("The 76 cycles are from the published NextSeq 500 run. The separate HiSeq 2500 "
                   "101-cycle paired-end run applies to bulk comparator libraries. The standard Nextera "
                   "index-read primer sites are shown, but the source does not report index-read "
                   "cycles for the plate pool.")


def oligos():
    return (oligo("1st_MmNSR_1 (example)",[Segment("first NSR",FIRST_NSR_1)]),oligo("2nd_MmNSR_2 (example)",[Segment("second NSR",SECOND_NSR_2)]),oligo("oligo(dT)18",[Segment("dT18","T"*18)]))


def population(*names):
    sc=Scene()
    for i,name in enumerate(names):sc.strand('population_'+str(i),[role(name)],label=name)
    return sc


def primer_pool(name,example):
    sc=Scene();sc.strand('example',[Segment(name,example)],label=name+' source ordering example')
    sc.strand('remaining_pool', [role(f'other members of the {NSR_POOL_SIZE}-hexamer pool')],
              label='independently synthesized primer species')
    return sc


def example_first_copy():
    """A first strand long enough for an independent second-primer contact."""
    return [
        Segment("Copied strand 5′ NSR", FIRST_NSR_1, inferred=True),
        Segment("Unknown copied RNA interval", "X" * 16, placeholder=True),
        Segment("Compatible second NSR site", revcomp(SECOND_NSR_2), inferred=True),
    ]


def first_strand_contact():
    primer = Segment("Source first NSR", FIRST_NSR_1)
    cdna = example_first_copy()
    rna = complement_segments(cdna)
    rna = [
        Segment(part.name, part.top.replace("T", "U"), placeholder=part.placeholder,
                bottom=source.top[::-1], inferred=True)
        for part, source in zip(rna, reversed(cdna), strict=True)
    ]
    view = Scene()
    view.strand("RNA", rna, label="Representative RNA window; transcript position unassigned", mod3="…")
    view.anneal("primer", [primer], to="RNA", pair=(primer.name, rna[-1].name),
                label="Printed 1st_MmNSR_1 primer", mod3="OH")
    return view


def second_strand_contact():
    cdna = Construct(example_first_copy(), name="First cDNA with a compatible 3′-side site")
    primer = Construct([Segment("Printed 2nd_MmNSR_2", SECOND_NSR_2)])
    return PrimerExtension(cdna, primer, len(SECOND_NSR_2),
        "The chosen second-strand oligo pairs downstream of the first-strand primer. "
        "The compatible transcript interval is inferred.")


def duplex():
    contact = second_strand_contact()
    copied = contact.product("Second cDNA derived from the indicated contact")
    view = Scene()
    view.strand("first cDNA", contact.template.segments, label="INFERRED — regional cDNA duplex")
    view.anneal("second cDNA", copied.segments, to="first cDNA",
                pair=(contact.primer.segments[0].name, contact.template.segments[-1].name))
    return view

def second_mixture():
    sc=duplex()
    for name in ('sample RNA templates','ERCC RNA templates','carried genomic-DNA/nuclease fragments'):
        sc.strand(name,[role(name)],label='independent carried '+name+'; later partition unassigned')
    return sc


def cleanup(g,key,template,reagent,state=None,library=False):
    selection=g.input(key+'_selection',reagent,MaterialKind.SELECTION)
    out=g.product(key+'_retained','physically recovered '+template.label,MaterialKind.LIBRARY if library else MaterialKind.MOLECULAR,state=state if state is not None else template.state)
    waste=g.product(key+'_waste','removed supernatant/washes',MaterialKind.WASTE)
    g.react(key,'Recover source-selected DNA fraction',StepKind.CLEANUP,((template,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),(out,waste),changes_molecule=False)
    g.discard(waste,'Source bead supernatant/wash transfer; identities of individual RNA/hydrolysis species in those fractions remain unassigned.')
    return out


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    sample=g.input('sample','1µl standard plate single-cell lysate or10pgRNA',MaterialKind.BIOLOGICAL,state=population('total RNA','possible contaminating genomic DNA'),primary=True)
    heat=g.input('initial_heat','70°C90s; hold4°C',MaterialKind.CONDITION)
    denatured=g.product('denatured','heat-treated standard plate sample',MaterialKind.MOLECULAR,state=sample.state)
    g.react('denature','Denature sample before genomic-DNA digestion',StepKind.THERMAL_TREATMENT,((sample,InputRole.TEMPLATE),(heat,InputRole.CONDITION)),(denatured,))
    dnase=g.input('dnase','DNase I Amplification Grade; initial30°C5min, retained in subsequent RT mixture',MaterialKind.CATALYST)
    ercc=g.input('ercc','ERCC RNA spike-in,1:5000000 in gDNA digestion mix',MaterialKind.BIOLOGICAL,state=population('independent ERCC RNA molecules'))
    cleaned=g.product('cleaned','RNA reaction mixture after contaminating-DNA digestion',MaterialKind.MOLECULAR,state=population('sample RNA','independent ERCC RNA','digested genomic-DNA fragments retained in reaction mixture'))
    carried_dnase = g.product('carried_dnase', 'DNase I retained in the digested lysate',
                              MaterialKind.CATALYST)
    g.react('digest_gdna', 'Digest contaminating genomic DNA with ERCC spike-in present',
            StepKind.DIGESTION,
            ((denatured, InputRole.TEMPLATE), (dnase, InputRole.CATALYST),
             (ercc, InputRole.SPIKE_IN)), (cleaned, carried_dnase))
    nsr=g.input('first_nsr', f'{NSR_POOL_SIZE} mouse first-strand hexamers',MaterialKind.OLIGO,state=primer_pool('1st_MmNSR_1',FIRST_NSR_1))
    dt=g.input('oligo_dt','oligo(dT)18',MaterialKind.OLIGO,state='T'*18)
    rt=g.input('rt','RNase-H-minus PrimeScript enzyme mix',MaterialKind.CATALYST)
    gp32=g.input('gp32','T4 gene32 single-strand-binding protein',MaterialKind.CONDITION)
    program=g.input('rt_program','25°C10min,30°C10min,37°C60min,50°C5min,94°C5min',MaterialKind.CONDITION)
    rt_subpopulations = population(
        'retained sample RNA templates', 'independent ERCC RNA templates',
        'nicked cDNA strands; RNA-hybrid pairing unassigned',
        'independent displaced single-strand cDNA copies',
        'carried genomic-DNA/nuclease product populations',
    )
    rt_subpopulations.strand(
        "regional first cDNA", example_first_copy(),
        label="INFERRED — representative first cDNA with intact 5′ NSR",
    )
    amplified = g.product('ramda_product', 'coupled RT-RamDA product mixture',
                          MaterialKind.MOLECULAR, state=rt_subpopulations, inferred=True)
    g.react('rt_ramda','INFERRED first-copy interval — coupled reverse transcription, cDNA nicking and displacement',StepKind.REVERSE_TRANSCRIPTION,((cleaned,InputRole.TEMPLATE),(nsr,InputRole.STRUCTURAL),(dt,InputRole.STRUCTURAL),(rt,InputRole.CATALYST),(carried_dnase,InputRole.CATALYST),(gp32,InputRole.CONDITION),(program,InputRole.CONDITION)),(amplified,))
    g.annotate(DetailView(
        'rt_ramda', 'INFERRED — one source NSR priming contact',
        'Supplementary Data 3 gives the intact 1st_MmNSR_1 order. Its reverse '
        'complement is shown as physical RNA. Extension proceeds into the upstream RNA. '
        'The figure supplies a compatible site, with no particular transcript or molecule count assigned.',
        state=first_strand_contact(),
    ))
    second=g.input('second_nsr', f'{NSR_POOL_SIZE} reverse-complement mouse hexamers for second-strand synthesis',MaterialKind.OLIGO,state=primer_pool('2nd_MmNSR_2',SECOND_NSR_2))
    kl=g.input('klenow','Klenow Fragment3′→5′exo−; ramp4→37°C1°C/min,37°C30min',MaterialKind.CATALYST)
    second_source = "Published Hayashi et al. Methods, standard plate library preparation, JATS line 182"
    second_buffer = g.input('second_buffer', 'NEB buffer 2 in second-strand mix',
                            MaterialKind.CONDITION, source=second_source)
    second_dntps = g.input('second_dntps', 'dNTPs in second-strand mix',
                           MaterialKind.MOLECULAR, source=second_source)
    ds=g.product('ds_cdna','second-strand-copied RamDA cDNA plus carried reaction components',MaterialKind.MOLECULAR,state=second_mixture())
    g.react('second_strand','INFERRED local duplex — synthesize complementary cDNA from the post-RT mixture',StepKind.EXTENSION,
            ((amplified,InputRole.TEMPLATE),(second,InputRole.STRUCTURAL),(kl,InputRole.CATALYST),
             (second_buffer,InputRole.CONDITION),(second_dntps,InputRole.STRUCTURAL)),
            (ds,),source=second_source)
    g.annotate(DetailView(
        'second_strand', 'INFERRED — one second-strand NSR contact',
        'The source second-strand NSR binds a distinct compatible site on the 3′ side of '
        'the representative cDNA. It can extend toward and copy the first-strand primer '
        'sequence at the 5′ end. The selected fragment shows this local interval only.',
        state=second_strand_contact(),
    ))
    g.declare_reviewed_scope((second_buffer.id,second_dntps.id),second_source)
    recovered=cleanup(g,'pre_tagment',ds,'15µl AMPureXP; washed bead-bound cDNA directly eluted in6µl1×TagmentDNA Buffer',duplex())
    loaded=g.input('xt_transposome','Nextera XT transposome adapters (S5/S7 transferred strands, mosaic-end complement)',MaterialKind.ADAPTER,
                 state=(ADAPTOR_S5, ADAPTOR_S7, ME_RC), inferred=True,
                 source=XT_SOURCE+'; standard Nextera transposase adapters, inferred')
    tn5=g.input('xt_tn5','Nextera XT Tn5',MaterialKind.CATALYST,
              source=SOURCE+' (2/5 volume of the kit reaction in the standard plate preparation)')
    tagged_region = Scene()
    for arm, name in ((XT_S5, "S5"), (XT_S7, "S7")):
        tagged_region.strand(f"{name} transferred strand", [arm, XT_MOSAIC_END, XT_INSERT],
                             label=f"INFERRED — regional {name}-tagged strand class")
    tagged=g.product('tagged','actual pre-PCR tagmented cDNA strand classes',
                     MaterialKind.MOLECULAR, state=tagged_region)
    other=g.product('other_ends','other tagmentation end classes',MaterialKind.MOLECULAR)
    g.react('tagment','INFERRED adapter interval — tagment double-stranded RamDA cDNA',
            StepKind.TAGMENTATION,((recovered,InputRole.TEMPLATE),(loaded,InputRole.STRUCTURAL),
            (tn5,InputRole.CATALYST)),(tagged,other),source=XT_SOURCE)
    neutralization_source = ("Illumina Nextera XT guide 15031942 Rev C, Neutralize NTA. "
                             "The study's precise guide revision and NT volume remain open.")
    nt = g.input('xt_neutralization_buffer', 'Nextera XT Neutralize Tagment Buffer reference',
                 MaterialKind.CONDITION, source=neutralization_source)
    stopped = g.product('stopped_tagmentation', 'Nextera XT reaction after neutralization',
                        MaterialKind.MOLECULAR, state=tagged.state)
    g.react('neutralize_tagmentation', 'Neutralize the tagmentation mixture before index PCR',
            StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE), (other, InputRole.TEMPLATE),
                                 (nt, InputRole.CONDITION)), (stopped,), source=neutralization_source)
    f = g.input('xt_forward', 'Nextera XT i5 index primer family (per-well member not printed)',
                MaterialKind.OLIGO, state=XT_I5_PRIMER, inferred=True, source=XT_SOURCE)
    r = g.input('xt_reverse', 'Nextera XT i7 index primer family (per-well member not printed)',
                MaterialKind.OLIGO, state=XT_I7_PRIMER, inferred=True, source=XT_SOURCE)
    pcr_source = "Hayashi et al. Methods, PMC5809388 JATS line 182; Nextera XT 15031942 Rev C, PCR Amplification"
    mix = g.input('xt_pcr_mix', 'Nextera PCR Master Mix (NPM) for the standard plate',
                  MaterialKind.MOLECULAR, source=pcr_source)
    pol = g.product('xt_pcr', 'Polymerase contribution of NPM', MaterialKind.CATALYST)
    remaining_mix = g.product('xt_pcr_mix_remainder', 'Other contributions of the same NPM stock',
                              MaterialKind.MOLECULAR)
    g.react('xt_pcr_mix_components', 'Identify the polymerase in the Nextera PCR Master Mix',
            StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (pol, remaining_mix),
            source=pcr_source, changes_molecule=False)
    founding_source = ("Hayashi et al. Methods, PMC5809388 line 182; "
                       "Illumina Nextera XT 15031942 v03, Amplify Libraries")
    primer_and_mix = ((f, InputRole.STRUCTURAL), (r, InputRole.STRUCTURAL),
                      (pol, InputRole.CATALYST), (remaining_mix, InputRole.STRUCTURAL))
    carried = tuple(
        (g.product(item.id + "_carried", item.label + " in the same PCR tube", item.kind,
                   state=item.state), port)
        for item, port in primer_and_mix
    )
    filled = Scene()
    filled.strand("top", XT_FILLED, label="INFERRED — filled S5-side strand")
    filled.anneal("bottom", complement_segments(XT_FILLED), to="top",
                  pair=(XT_MOSAIC_END.name + "'", XT_MOSAIC_END.name),
                  label="INFERRED — filled S7-side strand")
    filled.strand("other templates", [role("Other tagged classes and residual reaction material")])
    founding = g.product('xt_founding_mixture', 'Tag-derived cDNA after the guide initial extension hold',
                         MaterialKind.MOLECULAR, state=filled, inferred=True)
    g.react('xt_initial_hold', 'INFERRED — initial extension in the assembled Nextera XT PCR',
            StepKind.EXTENSION, ((stopped, InputRole.TEMPLATE), *primer_and_mix),
            (founding, *(item for item, _ in carried)), source=founding_source)
    g.declare_reviewed_scope(('xt_initial_hold',), founding_source)
    amp = g.product('amplified_library', 'standard plate indexed library', MaterialKind.MOLECULAR,
                    state=FINAL_LIBRARY, inferred=True)
    index_cycles = g.input('index_pcr_cycles', '13 library PCR cycles (standard plate method)',
                           MaterialKind.CONDITION, source=pcr_source)
    g.react('index_pcr', 'INFERRED adapter interval — add the indexed Nextera XT arms', StepKind.PCR,
            ((founding, InputRole.TEMPLATE), *carried, (index_cycles, InputRole.CONDITION)), (amp,),
            source=pcr_source, geometry=StrandPCRGeometry(
                founding.state,
                (PCRStrandContact("bottom", carried[0][0].id, XT_I5_PRIMER, len(S5)),
                 PCRStrandContact("top", carried[1][0].id, XT_I7_PRIMER, len(S7))),
                "The manufacturer's fixed 3′ handles pair on the inferred filled fragment. "
                "Index members, the two full native stock orders, and other template classes remain open.",
                template_id=founding.id))
    g.declare_reviewed_scope(('xt_pcr_mix', 'xt_pcr_mix_components'), pcr_source)
    library=cleanup(g,'post_pcr',amp,'1.2×AMPureXP;24µlTE elution',library=True)
    qc_source = "Published Hayashi et al. Methods, Sequencing, PMC5809388 JATS line 202"
    sample_for_qc = g.product('multina_aliquot', 'Analytical aliquot for MultiNA DNA-12000',
                              MaterialKind.QC)
    individual_stock = g.product('individual_library_stock', 'Indexed library stock retained for pooling',
                                 MaterialKind.LIBRARY,state=library.state)
    g.react('allocate_multina','Reserve library material for the MultiNA assay',StepKind.SPLIT,
            ((library,InputRole.TEMPLATE),),(sample_for_qc,individual_stock),source=qc_source)
    assay_kit = g.input('multina_kit','MultiNA DNA-12000 kit and reference marker',MaterialKind.CONDITION)
    spent = g.product('multina_spent','Analyzed MultiNA sample',MaterialKind.QC)
    estimate = g.product('multina_estimate','Individual library length and yield estimate',
                         MaterialKind.CONDITION)
    g.react('measure_multina','Evaluate library length and yield with MultiNA',StepKind.GENERIC,
            ((sample_for_qc,InputRole.TEMPLATE),(assay_kit,InputRole.CONDITION)),
            (spent,estimate),changes_molecule=False,source=qc_source)
    g.mark_terminal(Terminal(spent.id,Disposition.QC,'Separate analytical material.'))
    contribution = g.product('pool_contribution','Selected 200 fmol library contribution',
                             MaterialKind.LIBRARY,state=library.state)
    remainder = g.product('individual_library_remainder','Individual stock outside the pool',
                          MaterialKind.LIBRARY,state=library.state)
    g.react('allocate_pool_contribution','Allocate the library contribution using the MultiNA estimate',
            StepKind.SPLIT,((individual_stock,InputRole.TEMPLATE),(estimate,InputRole.CONDITION)),
            (contribution,remainder),source=qc_source)
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Library stock outside the pool.'))
    other_libraries = g.input('other_indexed_libraries','Other prepared indexed libraries',
                              MaterialKind.LIBRARY,primary=True)
    pooled = g.product('pooled_library','Pooled Nextera XT libraries',MaterialKind.LIBRARY,state=library.state)
    g.react('pool_libraries','Combine the selected indexed library contributions',StepKind.POOL,
            ((contribution,InputRole.TEMPLATE),(other_libraries,InputRole.TEMPLATE)),(pooled,),
            changes_molecule=False,source=qc_source)
    size_sample = g.product('pooled_size_aliquot', 'Pooled Bioanalyzer sizing aliquot',
                            MaterialKind.QC, state=pooled.state)
    quant_sample = g.product('pooled_quant_aliquot', 'Pooled KAPA quantification aliquot',
                             MaterialKind.QC, state=pooled.state)
    retained_pool = g.product('sequencing_pool', 'Pooled library retained after QC allocation',
                              MaterialKind.LIBRARY, state=pooled.state)
    g.react('allocate_pool_qc', 'Reserve pooled Bioanalyzer and KAPA assay aliquots', StepKind.SPLIT,
            ((pooled, InputRole.TEMPLATE),), (size_sample, quant_sample, retained_pool),
            changes_molecule=False, source=qc_source)
    sizing_kit = g.input('pooled_size_kit', 'Agilent High-Sensitivity DNA Kit', MaterialKind.CONDITION,
                         source=qc_source)
    sized = g.product('pooled_size_measured', 'Analyzed pooled-library sizing aliquot', MaterialKind.QC)
    g.react('measure_pooled_size', 'Measure average library length in the reported 150–3000 bp range',
            StepKind.GENERIC, ((size_sample, InputRole.TEMPLATE), (sizing_kit, InputRole.CONDITION)),
            (sized,), changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(sized.id, Disposition.QC, 'Sizing sample remains outside the sequencing stock.'))
    quant_kit = g.input('pooled_quant_kit', 'KAPA Library Quantification Kit (formulation not reported)',
                        MaterialKind.CONDITION, source=qc_source)
    quantified = g.product('pooled_quant_measured', 'Analyzed pooled-library quantification aliquot',
                           MaterialKind.QC)
    concentration = g.product('pooled_concentration', 'Measured concentration of the common pool',
                              MaterialKind.CONDITION)
    g.react('measure_pooled_concentration', 'Measure the concentration of the separate pooled-library aliquot',
            StepKind.GENERIC, ((quant_sample, InputRole.TEMPLATE), (quant_kit, InputRole.CONDITION)),
            (quantified, concentration), changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(quantified.id, Disposition.QC, 'Quantification sample remains outside sequencing.'))
    nextseq = g.input('nextseq_loading', 'Illumina NextSeq 500; pooled library at 1.5 pM',
                      MaterialKind.CONDITION, source=qc_source)
    submitted = g.product('loaded_library', 'Retained pooled library submitted for sequencing',
                          MaterialKind.LIBRARY, state=retained_pool.state)
    g.react('submit_pool', 'Submit the retained pool at the reported 1.5 pM', StepKind.GENERIC,
            ((retained_pool, InputRole.TEMPLATE), (concentration, InputRole.CONDITION),
             (nextseq, InputRole.CONDITION)), (submitted,), changes_molecule=False, source=qc_source)
    g.declare_reviewed_scope((
        'allocate_multina', 'multina_kit', 'measure_multina', 'allocate_pool_contribution',
        'other_indexed_libraries', 'pool_libraries', 'allocate_pool_qc', retained_pool.id,
        sizing_kit.id, 'measure_pooled_size', quant_kit.id, 'measure_pooled_concentration',
        nextseq.id, 'submit_pool', submitted.id,
    ), qc_source)
    g.sequence(submitted, SequencingPlan(library=submitted.state, primers=SEQ_PRIMERS, acquired_roles=('Read 1',),
                                        read_lengths={'Read 1': 76}, read_uses={'Read 1': 'include'},
                                        unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
                                        limitation=SEQUENCING_ENDING))
    g.annotate(Highlight('rt_ramda','One coupled amplification reaction','Supplementary Note1 describes RT, DNaseI nicking and gp32-assisted strand displacement within the same reaction; graph ordering does not invent separate nicking/RT reagent additions. NativeRNA and nuclease products are not physically discarded by catalysis.'))
    g.annotate(Highlight(
        'index_pcr', 'Reported C1 temperature',
        'The methods PDF prints 130 °C for the separate C1 genomic DNA digestion. '
        'The intended C1 setting remains open. The standard plate method shown here reports 30 °C.',
        slot=AnnotationSlot.INTRO,
    ))
    g.declare_reviewed_scope(('sample','initial_heat','denature','dnase','ercc','digest_gdna','first_nsr','oligo_dt','rt','gp32','rt_program','rt_ramda','second_nsr','klenow','second_strand','pre_tagment_selection','pre_tagment','xt_transposome','xt_tn5','tagment','xt_neutralization_buffer','neutralize_tagmentation','xt_forward','xt_reverse','xt_pcr','index_pcr','index_pcr_cycles','post_pcr_selection','post_pcr','post_pcr_retained'),SOURCE)
    return g.require_publishable()
