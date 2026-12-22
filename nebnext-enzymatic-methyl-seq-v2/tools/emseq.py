"""Vendor-revision-owned native molecular declaration."""
from chemdraw import Construct, Row, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import molecule, role
from protocol_graph import DetailView, ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Disposition, Terminal, SourceDiscrepancy, SourceClaim, AnnotationSlot
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex,dA_tailed_scene
from illumina import P5, P7, TRUSEQ_READ2
import seqprimers as sp
PCR_PRIMER_EXCEPTIONS = {
    'pcr': 'E8015 v2.0_7/26 §1.9 names one premixed LV UDI pair. '
           'The companion LV UDI manual gives expected index sequences only; NEB does '
           'not print the whole ordered primers, so first-copy contacts are not drawn.',
}
I5=feature('sample_i5','sample_index','unknown')
I7=feature('sample_i7','sample_index','unknown')
E3390_A1_I5 = 'CCTTTCAC'
E3390_A1_I7 = 'TCTTGTTT'
def ss(label,parts):return molecule(label,tuple(parts))
def recover(g,key,template,label,state=None,kind=M.MOLECULAR):
 reagent=g.input(key+'_selection',label,M.SELECTION)
 kept=g.product(key+'_retained','recovered '+template.label,kind,
                state=template.state if state is None else state,
                chemical_state=template.chemical_state if state is None else None)
 waste=g.product(key+'_waste','physically removed supernatant/washes or excluded bead fraction',M.WASTE)
 g.react(key,label,K.CLEANUP,((template,I.TEMPLATE),(reagent,I.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Physical non-retained fraction; complete species-specific depletion is not inferred.')
 return kept

def pcr(g,key,template,library,label,forward,reverse,polymerase,cond,symmetric=False):
 product=g.product(key+'_product',label+' product',M.MOLECULAR,
                   state=library,chemical_state=library,inferred=True)
 residual=g.product(key+'_residual','original-template and other co-carried molecular classes; recovery unassigned',M.MOLECULAR,state=template.state)
 inputs=[(template,I.TEMPLATE),(forward,I.STRUCTURAL),(polymerase,I.CATALYST),(cond,I.CONDITION)]
 if reverse is not None:inputs.insert(2,(reverse,I.STRUCTURAL))
 g.react(key,label,K.PCR,inputs,(product,residual),
         source='NEB E8015 manual v2.0_7/26 §§1.8–1.9; LV UDI manual v2.0_6/26, kit overview and Set 2A table',
         geometry=PCRGeometry.unavailable(
             template.state,
             reason='The deaminated original strands go directly into PCR. The LV UDI index windows '
                    'identify barcodes; NEB does not print the full LV UDI primer orders, so their '
                    'first contacts on the converted adaptor-bearing strands are not drawn.',
             symmetric_species=symmetric))
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'PCR does not chemically erase original templates or physically purify co-carried polymers; later recovery is unassigned.'))
 return product

def sequence(g,current):
 endpoint=current.chemical_state
 lib=g.product('library','source-qualified sequencing library',M.LIBRARY,state=endpoint)
 g.react('retain_library','Retain recovered library for sequencing',K.GENERIC,((current,I.TEMPLATE),),(lib,),changes_molecule=False)
 g.sequence(lib,SequencingPlan(
     library=endpoint, primers=SEQUENCING_CONTACTS, acquisition='unspecified',
     limitation='The vendor gives paired 76-, 100-, and 150-base read examples. '
                'This schematic has no selected instrument, index acquisition or run.'))
 return lib

TITLE='NEBNext Enzymatic Methyl-seq v2'
NOTES='01_nebnext-em-seq-v2.html'
SOURCE='<a href="https://www.neb.com/en/-/media/nebus/files/manuals/manuale8015.pdf?rev=224af38f17a145749b296dab1c27cea0">NEB E8015 manual v2.0_7/26</a>; LV UDI manual v2.0_6/26.'
TRIM_READ1='AGATCGGAAGAGCACACGTCTGAACTCCAGTCA'
TRIM_READ2='AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT'
FINAL_CAPTION = 'INFERRED — converted sample with standard dual-index Illumina termini'
SEQUENCING_CONTACTS = (
    sp.TRUSEQ['R1'],
    sp.custom('Read 2', 'TruSeq Read 2 contact in the printed trim interval', TRUSEQ_READ2[1:],
              'NEB E8015 v2.0_7/26, Compatibility and Adaptors',
              'The trim interval supports a 32-base contact; the outermost 5′ base is beyond it.'),
)


def sequencing_library(insert):
    return Construct((
        Segment('P5', P5, 'p5', inferred=True),
        Segment('LV UDI i5', 'N' * 8, 'cbc', feature=I5, placeholder=True, inferred=True),
        Segment('Read 2 trim interval on opposite strand', revcomp(TRIM_READ2), inferred=True),
        insert,
        Segment('Read 1 trim interval', TRIM_READ1, inferred=True),
        Segment('LV UDI i7', 'N' * 8, 'cbc', feature=I7, placeholder=True, inferred=True),
        Segment('P7 complement', revcomp(P7), 'p7', inferred=True),
    ), name='Inferred PCR product of one deaminated sample strand')


def example_index_windows():
    """Local PCR-product duplexes for the manufacturer’s E3390 A1 example."""
    scene = Scene()
    indexes = [('i5, forward-workflow orientation', E3390_A1_I5, I5),
               ('i7, expected read orientation', E3390_A1_I7, I7)]
    for label, sequence, index_feature in indexes:
        name = f'E3390 A1 example {label}'
        index = Segment(name, sequence, feature=index_feature)
        complement = Segment(name + ' complement', revcomp(sequence), feature=index_feature)
        independent = bool(scene.strands)
        scene.strand(name, [index], label=name)
        if independent:
            scene.blank(name)
        scene.anneal(name + ' complement', [complement], to=name,
                     pair=(complement.name, index.name))
    return scene
NAMES=('sample DNA','unmethylated lambda control','CpG-methylated pUC19 control')
def population(stage, *, adapted=False, ss_dna=False, carrier=False, names=NAMES):
    scene = Scene()
    for name in names:
        description = stage
        if name == 'unmethylated lambda control' and '5caC/5gmC' in stage:
            description = (
                'APOBEC C-to-U target in unmethylated control; no protected-site assignment'
                if 'U at' in stage else 'unmethylated control after protection reaction'
            )
        insert = Segment(name + ': ' + description, 'N' * 24, placeholder=True,
                         note='Schematic span. Native fragment bases are unassigned.')
        opposite, = complement_segments((insert,))
        for number, body in enumerate((insert, opposite)):
            strand = name + (' top' if number == 0 else ' bottom')
            parts = [body]
            if adapted:
                parts = [role(strand + ' adaptor boundary'), body,
                         role(strand + ' opposite adaptor boundary')]
            if number == 0 or ss_dna:
                independent = bool(scene.strands)
                label = name if not ss_dna else f'{name}, separate original strand {number + 1}'
                scene.strand(strand, parts, label=label)
                if independent:
                    scene.blank(strand)
            else:
                scene.anneal(strand, parts, to=name + ' top',
                             pair=(opposite.name, insert.name),
                             unpaired=tuple(part.name for part in parts if part is not body))
    if carrier:
        scene.strand('carrier', [role('NEBNext Carrier DNA; NEB does not specify its sequence or its protection, deamination and recovery')],
                     label='Independent carrier DNA')
        scene.blank('carrier')
    return scene

def dA_scenes(fragmented):
    return tuple(
        dA_tailed_scene(
            EndPreparedDuplex(Construct(fragmented.strands[name + " top"].segs),
                              five_prime_phosphate=None, three_prime_overhang="A"),
            label=name + " substrate with opposed 3′ dA tails")
        for name in NAMES
    )


ADAPTOR_SOURCE = ('NEB E8015 v2.0_7/26, Compatibility and Adaptors: NEBNext libraries '
                  'resemble TruSeq libraries; printed adaptor trim sequences')


def em_adaptor_view():
    """INFERRED EM-seq adaptor duplex end from the two printed E8015 trim sequences.

    The Read 1 trim interval minus its leading dA-tail base is the 5′ strand ligated to
    the sample 3′ dA; the reverse complement of the Read 2 trim interval ends in the 3′ dT
    that pairs with that dA.  Their 12-base terminal stem is the standard TruSeq/NEBNext
    adaptor stem.  The loop or fork joining the two arms beyond these intervals and the
    cytosine modification state of the native E7165AVIAL oligos are not printed by NEB.
    """
    five_stem = Segment('EM adaptor 5′ strand stem', TRIM_READ1[1:13], inferred=True)
    five_arm = Segment('EM adaptor 5′ strand Read 1 trim arm', TRIM_READ1[13:], inferred=True)
    tail = revcomp(TRIM_READ2)
    three_arm = Segment('EM adaptor 3′ strand Read 2 trim arm', tail[:-13], inferred=True)
    three_stem = Segment('EM adaptor 3′ strand stem', tail[-13:-1], inferred=True)
    tip = Segment('EM adaptor 3′ dT', tail[-1], inferred=True)
    sc = Scene()
    sc.strand('adaptor 5′ strand', [five_stem, five_arm],
              label='INFERRED EM adaptor 5′ strand (E8015 Read 1 trim sequence)')
    sc.anneal('adaptor 3′ strand', [three_arm, three_stem, tip], to='adaptor 5′ strand',
              pair=(three_stem.name, five_stem.name), unpaired=(three_arm.name,),
              label='INFERRED EM adaptor 3′ strand (E8015 Read 2 trim sequence)')
    end = sc.overhang('adaptor 3′ strand', tip.name, polarity='3-prime', owner='adapter',
                      text='inferred 3′ dT')
    return sc, end, (five_stem, five_arm), (three_arm, three_stem, tip)


def sealed_junction(substrate, adapter_view, donor_end, recipient_end):
    """Derive the conditional sealed sample region from the checked termini."""
    sample_top = substrate.strands[recipient_end.strand].segs
    sample_bottom = substrate.strands["bottom"].segs[:-1]
    five_stem, five_arm = adapter_view.strands['adaptor 5′ strand'].segs
    three_arm, three_stem, adapter_tip = adapter_view.strands[donor_end.strand].segs
    sc = Scene()
    sc.strand("top", [*sample_top, five_stem, five_arm], label="sample DNA to EM adaptor")
    sc.anneal("bottom", [three_arm, three_stem, adapter_tip, *sample_bottom], to="top",
              pair=(adapter_tip.name, recipient_end.first),
              unpaired=(three_arm.name,),
              label="EM adaptor to opposite sample strand")
    sc.junction("top", recipient_end.first, five_stem.name, "inferred seal")
    sc.junction("bottom", adapter_tip.name, sample_bottom[0].name, "inferred seal")
    sc.note("top", "The three populations share the modeled end geometry. "
                   "Adaptor arms follow the printed E8015 trim sequences; the joining "
                   "loop or fork beyond them is not printed.")
    return sc


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 dna=g.input('dna','selected0.1–10ng sample dsDNA',M.BIOLOGICAL,state=population('sample dsDNA before fragmentation', names=NAMES[:1]),primary=True)
 lam=g.input('lambda','unmethylated lambda control',M.MOLECULAR)
 puc=g.input('puc','CpG-methylated pUC19 control',M.MOLECULAR)
 shear=g.input('shear','UltraShear or Covaris fragmentation to approximately350bp',M.CONDITION)
 frag=g.product('fragmented','fragmented sample and independent controls',M.MOLECULAR,state=population('fragmented DNA'))
 g.react('fragment','The sample and controls become separate fragment populations',K.FRAGMENTATION,((dna,I.TEMPLATE),(lam,I.SPIKE_IN),(puc,I.SPIKE_IN),(shear,I.CONDITION)),(frag,))
 end_source = 'NEB E8015 manual v2.0_7/26, §1.2'
 prep = g.input('endprep', 'NEBNext Ultra II End Prep Enzyme Mix',
                M.CATALYST, source=end_source)
 prep_buffer = g.input('endprep_buffer', 'NEBNext Ultra II End Prep Reaction Buffer',
                       M.CONDITION, source=end_source)
 tailed_scenes = dA_scenes(frag.state)
 tailed = g.product('tailed', 'Opposed 3′ dA ends on the sample and independent controls',
                    M.MOLECULAR, state=tuple(row for n, scene in enumerate(tailed_scenes)
                                for row in ([Row()] if n else []) + scene.rows()))
 g.react('repair', 'End preparation leaves opposed 3′ dA overhangs',
         K.END_REPAIR, ((frag, I.TEMPLATE), (prep, I.CATALYST), (prep_buffer, I.CONDITION)),
         (tailed,), source=end_source)
 adapter=g.input('adapter','NEBNext EM-seq Adaptor (E7165AVIAL)',M.ADAPTER,source=ADAPTOR_SOURCE)
 ligase=g.input('ligase','NEBNext Ultra II Ligation Master Mix and Ligation Enhancer',M.CATALYST)
 ligation_condition=g.input('ligation_condition','20 °C, 15 min',M.CONDITION,source='NEB E8015 v2.0_7/26, §1.3')
 statement = ('E8015 Figure 1 and §§1.2–1.3 describe direct addition of EM-seq '
              'adaptor to repaired, dA-tailed DNA. INFERRED adaptor arms: the 5′ strand '
              'and the 3′-dT strand follow the printed TruSeq-type trim sequences, paired '
              'through the standard 12-base stem. NEB does not print the E7165AVIAL oligos, '
              'the loop or fork joining the arms, or their cytosine modification state.')
 end_view, donor_end, _, _ = em_adaptor_view()
 sample = tailed_scenes[0]
 recipient_end = next(end for end in sample.overhangs if end.strand == "top")
 geometry = AdapterLigationGeometry.known(
     'cohesive', sample, end_view, contact_pairs=((donor_end, recipient_end),),
     statement=statement)
 sealed_sample = sealed_junction(sample, end_view, donor_end, recipient_end)
 adapted = g.product(
     'adapted', 'native adaptor-ligated DNA', M.MOLECULAR, inferred=True,
     state=tuple(sealed_sample.rows() + [Row()] +
                 population('adapter-ligated insert', adapted=True, names=NAMES[1:]).rows()))
 g.react('ligate', 'INFERRED — The EM adaptor joins a dA-tailed fragment', K.LIGATION,
         ((tailed, I.TEMPLATE), (adapter, I.STRUCTURAL), (ligase, I.CATALYST),
          (ligation_condition, I.CONDITION)),
         (adapted,), geometry=geometry)
 ligated=recover(g,'ligated_cleanup',adapted,'§1.4 1X93µl beads; selected≤10ng branch27µl elution')
 carrier=g.input('carrier','§1.4.9B add1µl NEBNext CarrierDNA after recovery',M.MOLECULAR)
 carrier_view = ss('carrier', (role('Independent carrier DNA added after ligation'),))
 mixed=g.product('carrier_added','three adapted DNA populations plus independent carrier',
                 M.MOLECULAR,state=tuple(ligated.state) + (Row(),) + tuple(carrier_view.rows()))
 g.react('add_carrier','Add carrier for selected≤10ng branch',K.GENERIC,((ligated,I.TEMPLATE),(carrier,I.SPIKE_IN)),(mixed,),changes_molecule=False)
 protect=g.input('protect','TET2/T4-BGT/UDP-glucose/FeII:37C1h; source low-input dilution',M.CATALYST)
 protected=g.product('protected','physical5caC/5gmC protected DNA',M.MOLECULAR,state=population('protected5caC/5gmC plus unmodifiedC',adapted=True,carrier=True))
 g.react('protect_dna','Modified cytosines become protected forms',K.CHEMICAL_CONVERSION,((mixed,I.TEMPLATE),(protect,I.CATALYST)),(protected,))
 stop=g.input('stop','StopReagent37C30min',M.CONDITION)
 stopped=g.product('stopped','stopped protection reaction',M.MOLECULAR,state=protected.state)
 g.react('stop_oxidation','Stop oxidation',K.QUENCHING,((protected,I.TEMPLATE),(stop,I.CONDITION)),(stopped,),changes_molecule=False)
 cleaned=recover(g,'protected_cleanup',stopped,'§1.6 1X50µl beads;16µl protected DNA')
 denat=g.input('denaturant','selected formamide branch:4µl/85C10min then ice; NaOH alternative separate',M.CONDITION)
 singles_state=population('physical protected original strand; unmodifiedC',adapted=True,ss_dna=True)
 top_state=Scene();bottom_state=Scene()
 for key,strand in singles_state.strands.items():
  target=top_state if key.endswith(' top') else bottom_state
  independent = bool(target.strands)
  target.strand(key,strand.segs,label=strand.label)
  if independent:
   target.blank(key)
 singles=g.product('single_strands_top','protected original top-strand classes',M.MOLECULAR,state=top_state)
 bottoms=g.product('single_strands_bottom','protected original bottom-strand classes',M.MOLECULAR,state=bottom_state)
 carrier_original=g.product('carrier_denatured','independent native carrier population after denaturation',M.MOLECULAR,state=ss('carrier',(role('NEBNext Carrier DNA; strand and chemical state not specified by NEB'),)))
 g.react('denature','The protected duplex separates into original DNA strands',K.STRAND_SEPARATION,((cleaned,I.TEMPLATE),(denat,I.CONDITION)),(singles,bottoms,carrier_original))
 enzyme=g.input('apobec','APOBEC and deamination reagents §1.8; no cleanup before PCR',M.CATALYST)
 converted=g.product('converted','physical C-to-U original strands',M.MOLECULAR,state=population('U at formerly unmodifiedC;5caC/5gmC retained',adapted=True,ss_dna=True,carrier=True))
 g.react('deaminate','Unmodified cytosine becomes uracil on the original strand',K.CHEMICAL_CONVERSION,((singles,I.TEMPLATE),(bottoms,I.TEMPLATE),(carrier_original,I.TEMPLATE),(enzyme,I.CATALYST)),(converted,))
 primer_pair=g.input('lv_udi_primer_pair','One 5 µL premixed LV UDI primer pair',M.MOLECULAR)
 f=g.product('forward','Forward primer from the premixed LV UDI well',M.OLIGO)
 r=g.product('reverse','Reverse primer from the same premixed LV UDI well',M.OLIGO)
 g.react('lv_udi_components','Identify the primers within one supplied well aliquot',K.GENERIC,
         ((primer_pair,I.TEMPLATE),),(f,r),changes_molecule=False)
 pol=g.input('q5u','NEBNext Q5U Master Mix',M.CATALYST)
 pcr_cond=g.input('pcr_cond','4–14 cycles, set by input amount',M.CONDITION,source='NEB E8015 v2.0_7/26, §1.9')
 original = converted.state.strands[NAMES[0] + ' top'].segs[1]
 copied_insert = Segment('converted sample insert', original.top, placeholder=True,
                         note='Symbolic sample span after PCR. Protected sites report C and converted sites report T.')
 library = sequencing_library(copied_insert)
 amp=pcr(g,'pcr',converted,library,
         'PCR copies the converted strands and incorporates sample indexes',f,r,pol,pcr_cond)
 g.annotate(DetailView('pcr', 'Two local index windows from E3390 well A1',
                       'LV UDI Table 3.1 supplies the expected 8-base index sequences. '
                       'In the inferred standard dual-index library they sit between P5/P7 '
                       'and the TruSeq-type adaptor arms. E8015 lets the user choose any '
                       'well, so this is one example pair, not a fixed member.', state=example_index_windows()))
 conversion_view=Scene()
 uracil=Segment('deaminated original dU','U')
 adenine=Segment('first daughter dA','A')
 thymine=Segment('sense daughter dT','T')
 conversion_view.strand('converted original',(uracil,),label='Representative unmodified sample C after deamination')
 conversion_view.anneal('first DNA copy',(adenine,),to='converted original',
                         pair=(adenine.name,uracil.name),label='Copy on the dU-bearing original')
 conversion_view.strand('sense DNA copy',(thymine,),label='Later ordinary-DNA copy of the dA-containing daughter')
 conversion_view.anneal('paired DNA copy',(adenine,),to='sense DNA copy',
                         pair=(adenine.name,thymine.name))
 conversion_view.blank('sense DNA copy')
 g.annotate(DetailView('pcr', 'C-to-U sample site copied into ordinary DNA',
                       'E8015 v2.0 describes chemical conversion and Q5U PCR. The local view '
                       'follows a representative unmodified sample cytosine into a dU-bearing original. '
                       'Its dA copy provides the template for the later dT sense interval. '
                       'This example supplies no primer contact or specific genomic site.',
                       state=conversion_view))
 clean=recover(g,'pcr_cleanup',amp,'§1.10 0.8X72µl bead cleanup')
 qc_sample = g.product('library_qc_sample', 'Aliquot for library sizing and concentration measurement',
                       M.QC)
 retained = g.product('library_after_qc', 'Recovered library stock retained for sequencing',
                      M.MOLECULAR, state=clean.state, chemical_state=clean.chemical_state)
 g.react('library_qc_allocate', 'Allocate a separate library aliquot for TapeStation or Bioanalyzer',
         K.SPLIT, ((clean, I.TEMPLATE),), (qc_sample, retained),
         source='NEBNext E8015 manual v2.0_7/26, §1.11.1.')
 qc_source = 'NEBNext E8015 manual v2.0_7/26, §1.11.1'
 analyzer = g.input('qc_analyzer', 'TapeStation or Bioanalyzer', M.CONDITION, source=qc_source)
 result = g.product('library_qc_result', 'Analytical size distribution and concentration', M.QC)
 g.react('measure_library_qc', 'Measure library size distribution and concentration', K.GENERIC,
         ((qc_sample, I.TEMPLATE), (analyzer, I.CONDITION)), (result,),
         changes_molecule=False, source=qc_source)
 g.mark_terminal(Terminal(result.id, Disposition.QC, 'Independent analytical material.'))
 g.declare_reviewed_scope((analyzer.id, 'measure_library_qc'), qc_source)
 sequence(g,retained)
 g.annotate(SourceDiscrepancy('pcr','LV index kit identifiers in E8015',(
 SourceClaim('E8015v2.0_7/26 required materials/overview','E3390 and E3392'),SourceClaim('same manual Fig1caption','E3900 and E3902'),SourceClaim('LVUDI manualv2.0_6/26 title/indexsets','E3390 and E3392')),'Use the identified E3390/E3392 kits; the index well is chosen by the user.','Required-materials list agrees with dedicated LVUDI original.','No vendor correction confirmed; older revisions not compared.',slot=AnnotationSlot.INTRO))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('dna','lambda','puc','shear','fragment','endprep','endprep_buffer','repair','adapter','ligase','ligation_condition','ligate','ligated_cleanup_selection','ligated_cleanup','carrier','add_carrier','protect','protect_dna','stop','stop_oxidation','protected_cleanup_selection','protected_cleanup','denaturant','denature','apobec','deaminate','lv_udi_primer_pair','lv_udi_components','forward','reverse','q5u','pcr_cond','pcr','pcr_cleanup_selection','pcr_cleanup','library_qc_allocate','retain_library','library')
