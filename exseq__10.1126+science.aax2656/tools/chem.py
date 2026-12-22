"""Untargeted ExSeq optical and ex-situ libraries for the selected mouse specimen."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,SourceCoverage
from chemdraw import Construct, MolecularState, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry, circularize_ssdna
from pcr import PCRGeometry, PCRPrimer
from tagmentation import compact_gapped_duplex, loaded_tn5_adapter
import illumina as il
import nextera as nx
import seqprimers as sp
from protocol_model import molecule, role

SUPPLEMENT = 'https://synthneuro.org/wp-content/uploads/2021/08/21-01-alon-FULL.pdf'
AUTHORITY = ('Published Science 371, eaax2656 (29 January 2021), Figure 1 and '
             'supplementary Methods for the 50 µm mouse hippocampal specimen.')
RT_FIXED_ARM = 'TCTCGGGAACGCTGAAGA'
RCA_PRIMER_ORDER = 'TCTTCAGCGTTCCCGA*G*A'


def rt_state(copied=False):
    segments = [Segment('Published fixed RT arm', RT_FIXED_ARM),
                Segment('Random priming octamer', 'N' * 8, placeholder=True)]
    label = 'Phosphorylated random RT primer'
    if copied:
        segments.append(Segment('Copied mouse RNA', '…', placeholder=True))
        label = 'Linear cDNA before size restriction'
    scene = Scene()
    scene.strand('cDNA' if copied else 'RT primer', segments, label=label, mod5='P')
    return MolecularState(label, tuple(scene.rows()))


# Figure S5A shows this endogenous Nptx1 fragment and the position of its repeat seam.
# Only the fixed arm, the terminal excerpt and the example octamer are displayed here.
NPTX1_OCTAMER = 'ATCTCCTA'
NPTX1_END = 'GGTCCCTTACACACCCTCAAGAT'
OPTICAL_PRIMERS = tuple(RT_FIXED_ARM[offset:] for offset in range(5))
OPTICAL_SOURCE = 'Alon et al. Science supplementary Fig. S5A and Data Analysis, supported by NIHMS1670746 Table S1'
XT_SOURCE = ('Named Nextera XT DNA Library Preparation and Index Kits in ExSeq supplementary Methods. '
             'Illumina Adapter Sequences #1000000002694 v22, Nextera Transposase Adapters and PCR Primers.')
XT_GUIDE = 'Illumina Nextera XT 15031942, Amplify Libraries, initial 72 °C hold'


def rca_primer_state():
    sequence = RCA_PRIMER_ORDER.replace('*', '')
    scene = Scene()
    scene.strand('RCA primer', [Segment('Published RCA primer', sequence)], label='Protected RCA primer')
    scene.note('RCA primer', 'The two terminal backbone linkages are phosphorothioates.')
    return scene


def selected_cdna():
    return Construct([
        Segment('Fixed RT arm', RT_FIXED_ARM), Segment('Nptx1 example octamer', NPTX1_OCTAMER),
        role('Other Nptx1 sequence', length_bp=95 - len(NPTX1_OCTAMER) - len(NPTX1_END)),
        Segment('Published Nptx1 cDNA terminal excerpt', NPTX1_END),
    ], name='Nptx1 cDNA reconstructed by the study')


def optical_landmark():
    return [Segment('Published copied RT landmark', revcomp(RT_FIXED_ARM)),
            Segment('Copied Nptx1 terminal excerpt', revcomp(NPTX1_END))]


def optical_repeat(*, anneal=False, probe=False, sealed=False):
    """Two windows from the same amplicon repeat with the selected N-primer register."""
    rest = 95 - len(NPTX1_END)
    lead = [role('Upstream amplicon repeat interval')]
    for number in (1, 2):
        for part in optical_landmark():
            lead.append(Segment(f'{part.name} {number}', part.top))
        lead.append(role(f'Other Nptx1 sequence in repeat {number}', length_bp=rest))
    scene = Scene()
    name = 'RCA template'
    scene.strand(name, lead, label='Repeated Nptx1 cDNA in the gel', repeat_template=True)
    if not anneal:
        return scene
    primer = Segment('Phosphorylated sequencing primer N', OPTICAL_PRIMERS[0])
    reporter = Segment('Illustrative fluorescent probe footprint', 'N' * 8, placeholder=True)
    primer_site = 'Published copied RT landmark 1'
    target_site = 'Copied Nptx1 terminal excerpt 1'
    # The antiparallel optical primer exposes the 5′ end toward the copied terminal excerpt.
    if sealed:
        scene.anneal('Ligation product', [reporter, primer], to=name,
                     pair=(primer.name, primer_site))
        scene.junction('Ligation product', reporter.name, primer.name, 'Sealed probe–primer junction')
    else:
        scene.anneal('Sequencing primer N', [primer], to=name, pair=(primer.name, primer_site), mod5='P')
        scene.mark_repeat_read(name, 'Sequencing primer N', 17, 'Adjacent bases used for the optical match',
                               primer_end='5-prime')
        if probe:
            scene.anneal('Fluorescent probe', [reporter], to=name,
                         pair=(reporter.name, target_site), mod3='OH')
            scene.ligation_end('Sequencing primer N', primer.name, kind='splinted',
                               polarity='5-prime', owner='substrate', text='Primer 5′ phosphate')
            scene.ligation_end('Fluorescent probe', reporter.name, kind='splinted',
                               polarity='3-prime', text='Probe 3′ hydroxyl')
    return scene


def xt_adapter_parts():
    return tuple([Segment(tag, handle, tag, inferred=True), Segment('Mosaic end', nx.ME, 'me', inferred=True)]
                 for tag, handle in (('s5', nx.S5), ('s7', nx.S7)))


def xt_loaded_stock():
    s5, s7 = xt_adapter_parts()
    stock = loaded_tn5_adapter(s5, mosaic_end='Mosaic end', label='Representative Nextera XT s5 arm')
    stock.strand('s7 transfer', s7, label='Representative Nextera XT s7 arm')
    stock.anneal('s7 short adapter', [Segment('Mosaic complement', nx.ME_RC, 'me', inferred=True)],
                 to='s7 transfer', pair=('Mosaic complement', 'Mosaic end'), mod5='p')
    return stock


def xt_fragment_parts():
    s5, s7 = xt_adapter_parts()
    left = Segment('Left insert stagger', 'X' * nx.TAGMENTATION_GAP, placeholder=True)
    right = Segment('Right insert stagger', 'X' * nx.TAGMENTATION_GAP, placeholder=True)
    return s5, s7, left, optical_landmark(), right


def xt_gapped_fragment():
    s5, s7, left, landmark, right = xt_fragment_parts()
    fragment = Scene()
    fragment.strand('s5 strand', [*s5, left, *landmark], label='Inferred s5 transfer at one 5′ end')
    fragment.anneal('s7 strand', [*s7, *complement_segments([*landmark, right])], to='s5 strand',
                    pair=(landmark[0].name + "'", landmark[0].name),
                    label='Inferred s7 transfer at the other 5′ end')
    for short, parent in (('left short adapter', 's5 strand'), ('right short adapter', 's7 strand')):
        fragment.anneal(short, [Segment('Mosaic complement', nx.ME_RC, 'me')],
                        to=parent, pair=('Mosaic complement', 'Mosaic end'), above=parent == 's7 strand')
    return compact_gapped_duplex(fragment, top='s5 strand', bottom='s7 strand',
                                 left_short='left short adapter', right_short='right short adapter',
                                 gap_nt=nx.TAGMENTATION_GAP)


def xt_filled_fragment():
    s5, s7, left, landmark, right = xt_fragment_parts()
    return Construct([*s5, left, *landmark, right, *complement_segments(s7)],
                     name='ExSeq amplicon fragment after inferred XT gap fill')


def xt_primer(name, tail_name, tail, site, identifier):
    return Construct([Segment(tail_name, tail, tail_name.lower(), inferred=True),
                      Segment(identifier + ' kit index', 'N' * 8, 'cbc', inferred=True,
                              feature=feature('exseq.' + identifier, 'sample_index', 'unknown')),
                      Segment('XT PCR contact', site, inferred=True)], name=name)


XT_I5 = xt_primer('XT forward indexing primer family', 'P5', il.P5, nx.S5, 'i5')
XT_I7 = xt_primer('XT reverse indexing primer family', 'P7', il.P7, nx.S7, 'i7')
XT_FILLED = xt_filled_fragment()
EX_SITU_LIBRARY = Construct([*XT_I5.segments[:-1], *XT_FILLED, *complement_segments(XT_I7.segments[:-1])],
                            name='Representative ExSeq XT library with known terminal adapters')


class B:
    def __init__(self):
        self.g=ProtocolGraph('ExSeq selecteduntargeted expandedRNA→in-situ/ex-situreadout',authority=AUTHORITY,representation='published_instance');self.x=self.g.input('source','Sourceintactbiologicaltissue withnativeRNA; selecteduntargetedworkflow, sample-specificconditionsunassembled',K.BIOLOGICAL,primary=True)
    def stock(self,k,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(k,label,kind,**kw),role)
    def cond(self,k,label):return self.stock(k,label,K.CONDITION,R.CONDITION)
    def op(self,k,label,kind=S.MAGIC,ins=(),product='Actualsourcepreparation; wholeoccupiedmolecules/conditions/yieldunassembled',state=None,chemical_state=None,**kw):
        y=self.g.product(k+'_product',product,K.MOLECULAR,state=state,chemical_state=chemical_state)
        if kind==S.MAGIC:kw.setdefault('reason','Positivepublishedmainboundary; Detailed molecular products for this reaction remain unassembled.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(k,label,kind,((self.x,R.TEMPLATE),)+tuple(ins),(y,),**kw);self.x=y


# Fixed target inventory independently checked against the printed published article.
PREPARATION_SCOPE = ('source', 'fix', 'fixation_supplies', 'labelx', 'labelx_reagent',
                     'labelx_buffer', 'polymerize', 'swellable_gel', 'gelling_condition', 'digest',
                     'digestion_supplies', 'expand', 'expansion_water', 'reembed',
                     'uncharged_gel', 'reembedding_condition', 'passivate', 'passivation_supplies',
                     'coupling_condition', 'passivation_finish', 'borate_ethanolamine',
                     'endogenous_dna_digest', 'dnase_i', 'library_inventory',
                     'library_components', 'reverse_transcribe', 'anchor_cdna', 'cdna_fixative',
                     'size_restrict', 'size_supplies', 'rna_digestion_supplies', 'circularize',
                     'rca_primer_anneal', 'rca_components', 'rca', 'crosslink_amplicons',
                     'amplicon_crosslinker', 'quench_crosslinks', 'tris_quench')
READOUT_SCOPE = ('anneal_sequencing_primer', 'in_situ_oligos', 'ligate_fluorescent_probe',
                 'solid_probes', 'in_situ_other', 'image_first_ligation', 'in_situ_sequencing',
                 'quick_cip', 'solid_cleave_buffers', 'solid_dephosphorylate', 'solid_cleave',
                 'solid_cycle_wash_buffer', 'solid_wash_cleavage', 'solid_religate',
                 'solid_wash_ligation', 'solid_image_next',
                 'strip_primer', 'strip_solution', 'strip_wash', 'wash_stripped_specimen', 'digest_hydrogel',
                 'periodate', 'gel_digestion_condition', 'disperse_hydrogel', 'vortex_condition', 'extract_amplicons', 'elution_supplies',
                 'second_strand', 'second_strand_supply',
                 'duplex_cleanup', 'duplex_cleanup_supply', 'tagment', 'xt_adapter',
                 'xt_transposase', 'ex_situ_library', 'index_forward', 'index_reverse',
                 'loading_allocate', 'load', 'library')
def reviewed_inventory(g):
    g.declare_reviewed_scope(PREPARATION_SCOPE,'PrintedpublishedScience371eaax2656/29Jan2021, finalauthor-hostedPDF: MethodsSummary2136–2148/2329–2342, Results224–240/565–572, actualFig1PDFp3. LabelX/gel/passivationclasses and actualfunctionalenzymaticinventory; published supplementary Methods identify the selected RT primer; whole downstream structures remain unassembled.')
    g.declare_reviewed_scope(READOUT_SCOPE,'SamepublishedMethodsSummary/actualFig1C: opticalin-situreadout thenphysicalampliconrecovery/ex-situIlluminaresequencing. The supplementary Ex situ sequencing section reports NextSeq 500 paired-end 2 × 150 for this specimen. The source optical landmark and manufacturer XT structures support the represented intervals and common PCR ends. Historical index selections remain open.')
    g.declare_reviewed_scope((
        'dnase_buffer', 'dnase_inactivation', 'dnase_heat', 'wash_dnase', 'dnase_pbs',
        'wash_before_circularization', 'circularization_rinse_water',
    ), 'Published ExSeq Supplementary Methods, Library preparation for in situ sequencing, PDF pp. 20–21.')
    g.cover_source_item(SourceCoverage('source_scope','modelled','library'))
    g.cover_source_item(SourceCoverage('computational_matching','modelled','extract_amplicons'))

def protocol_graph():
    b=B();g=b.g
    b.op('fix', 'Perfusion and post-fixation of the Fig. 2E mouse brain specimen',
         kind=S.CROSS_LINKING,
         ins=(b.cond('fixation_supplies', 'Source paraformaldehyde fixation for the 50 µm route'),),
         product='Fixed mouse brain specimen; occupied cross-links unresolved')
    b.op('labelx', 'Treat RNA with the source LabelX anchoring reagent',
         kind=S.CHEMICAL_CONVERSION,
         ins=(b.stock('labelx_reagent', 'Label IT Amine reagent modified with acryloyl-X'),
              b.cond('labelx_buffer', 'ExSeq RNA anchoring in MOPS buffer')),
         product='LabelX-treated RNA in tissue; individual occupied RNA adducts unresolved')
    b.op('polymerize', 'Anchor labelled RNA in the swellable hydrogel',
         kind=S.CHEMICAL_CONVERSION,
         ins=(b.stock('swellable_gel', 'Source acrylate/acrylamide gelling mixture'),
              b.cond('gelling_condition', 'Source thermal polymerization')),
         product='RNA-bearing charged hydrogel; individual anchor adducts unresolved')
    b.op('digest', 'Soften the gelled specimen by protease digestion before expansion',
         kind=S.DEPROTEINIZATION,
         ins=(b.stock('digestion_supplies', 'Source Proteinase K digestion mixture',
                      K.CATALYST, R.CATALYST),),
         product='Digested gelled specimen with anchored RNA; retained protein species unresolved')
    b.op('expand','Sourceexpandswithwater; RNAremainsgelanchored',S.GENERIC,(b.cond('expansion_water','Actualwaterexpansionconditions; sampleexpansionfactor/volumeunassigned'),),product='ActualexpandedRNA-bearinggel, notnewtranscripts/sequenceconversion')
    b.op('reembed', 'Re-embed the expanded specimen in a non-expanding polyacrylamide gel',
         kind=S.CHEMICAL_CONVERSION,
         ins=(b.stock('uncharged_gel', 'Source acrylamide and bisacrylamide re-embedding mixture'),
              b.cond('reembedding_condition', 'Source nitrogen exposure and thermal polymerization')),
         product='Re-embedded expanded gel; polymer architecture unresolved')
    b.op('passivate', 'Couple ethanolamine to gel carboxyl groups',
         kind=S.CHEMICAL_CONVERSION,
         ins=(b.stock('passivation_supplies', 'Source EDC, NHS and ethanolamine treatment'),
              b.cond('coupling_condition', 'Source MES-buffered coupling')),
         product='Gel after first passivation treatment; extent of amidation unresolved')
    b.op('passivation_finish', 'Continue passivation with ethanolamine in borate',
         kind=S.CHEMICAL_CONVERSION,
         ins=(b.cond('borate_ethanolamine', 'Source borate-buffered ethanolamine treatment'),),
         product='Passivated gel bearing anchored RNA; residual carboxyl groups unresolved')
    digest_source = 'Published ExSeq Supplementary Methods, Library preparation for in situ sequencing'
    b.op('endogenous_dna_digest', 'Digest endogenous DNA before reverse transcription',
         kind=S.DIGESTION,
         ins=(b.stock('dnase_i', 'DNase I', K.CATALYST, R.CATALYST),
              b.cond('dnase_buffer', 'DNase I buffer with RNase inhibitor')),
         product='RNA-bearing gel in the DNase I reaction mixture',
         source=digest_source)
    b.op('dnase_inactivation', 'Heat-inactivate DNase I before the PBS wash',
         kind=S.GENERIC, ins=(b.cond('dnase_heat', 'DNase I heat inactivation'),),
         product='RNA-bearing gel after DNase I heat inactivation', source=digest_source)
    washed_gel = g.product('dnase_washed_gel', 'PBS-washed RNA-bearing gel for reverse transcription',
                           K.MOLECULAR)
    dnase_rinse = g.product('dnase_rinse', 'Removed DNase workup and PBS wash liquid', K.WASTE)
    g.react('wash_dnase', 'Wash the gel with PBS before reverse transcription',
            S.CLEANUP, ((b.x, R.TEMPLATE), b.cond('dnase_pbs', '1× PBS')),
            (washed_gel, dnase_rinse), source=digest_source)
    g.discard(dnase_rinse, 'Discarded reaction and wash liquid. Residual DNA in the gel is unresolved.')
    b.x = washed_gel
    # Aggregate functional inventory is NOT evidence that these supplies were one premix or separately fresh doses.
    inv=g.input('library_inventory','Aggregateactualuntargetedin-situlibrarysupplies; physicalpackaging/stockcounts/internalallocationsunassigned',K.MOLECULAR)
    specs=[('rt_primer',K.OLIGO,'Published phosphorylated random RT primer for the 50 µm mouse slice',R.STRUCTURAL),('rt_enzyme',K.CATALYST,'SuperScript IV reverse transcriptase',R.CATALYST),('rt_nt',K.MOLECULAR,'dNTPs, inosine and aminoallyl-dUTP in the selected RT',R.STRUCTURAL),('circle_supplies',K.CATALYST,'CircLigase II circularization mixture; exact substrate junction unassembled',R.CATALYST),('rca_supplies',K.MOLECULAR,'Actualrolling-circle-amplificationfunctionalreactioninventory; nucleotide/polymeraseallocationsandidentitiesunassembled',R.STRUCTURAL),('rca_priming',K.OLIGO,'Phosphorothioate-protected RCA primer complementary to the fixed RT arm',R.STRUCTURAL)]
    out=[g.product(k, label, kind, state=rt_state() if k == 'rt_primer' else rca_primer_state() if k == 'rca_priming' else None) for k, kind, label, role in specs];g.react('library_components','Functionalinventorybookkeeping; notphysicalseparation/premixorclaimoffreshduplicateadditions',S.GENERIC,((inv,R.TEMPLATE),),tuple(out),changes_molecule=False)
    g.react('reverse_transcribe','Reverse transcribe endogenous RNA in the expanded, passivated 50 µm mouse slice',S.REVERSE_TRANSCRIPTION,((b.x,R.TEMPLATE),(out[0],R.STRUCTURAL),(out[1],R.CATALYST),(out[2],R.STRUCTURAL)),(g.product('cdna','Linear cDNA with the primer-derived arm and a variable copied tract',K.MOLECULAR, state=rt_state(copied=True)),));b.x=g.materials['cdna']
    b.op('anchor_cdna', 'Anchor aminoallyl-modified cDNA in the gel after reverse transcription',
         kind=S.CROSS_LINKING,
         ins=(b.cond('cdna_fixative', 'Source formaldehyde post-fixation for the 50 µm specimen'),),
         product='Gel-retained cDNA preparation; occupied cross-links unresolved')
    processed_body = selected_cdna()
    processed_view = molecule('Size-restricted single-stranded cDNA in the gel', tuple(processed_body))
    b.op('size_restrict', 'Remove RNA and restrict cDNA fragment length in the same treatment',
         kind=S.DIGESTION,
         ins=(b.stock('size_supplies', 'Source Endonuclease V', K.CATALYST, R.CATALYST),
              b.stock('rna_digestion_supplies', 'Source RNase blend and RNase H',
                      K.CATALYST, R.CATALYST)),
         product='Size-restricted cDNA, illustrated by the published Nptx1 molecule',
         state=processed_view)
    rinsed_cdna = g.product('pre_circle_cdna', 'Rinsed gel containing processed cDNA',
                            K.MOLECULAR, state=processed_view)
    phosphate_rinse = g.product('phosphate_rinse', 'Excluded nuclease-free water rinses', K.WASTE)
    g.react('wash_before_circularization', 'Rinse the gel twice to remove phosphate before circularization',
            S.CLEANUP, ((b.x, R.TEMPLATE),
                        b.cond('circularization_rinse_water', 'Nuclease-free water')),
            (rinsed_cdna, phosphate_rinse), source=digest_source)
    g.discard(phosphate_rinse, 'Discarded rinse liquid. The remaining phosphate level is unresolved.')
    b.x = rinsed_cdna
    circle = circularize_ssdna(processed_body, five_prime_phosphate=True)
    b.op('circularize', 'Close the selected single-stranded cDNA with CircLigase II',
         kind=S.CIRCULARIZATION, ins=((out[3], R.CATALYST),), state=circle,
         geometry=CircularizationGeometry.known(
             'single-strand intramolecular ligation',
             statement='The supplemental Methods specify CircLigase II closure after RNA removal. '
                       'The selected Nptx1 class joins the published terminal excerpt to the known RT arm.'),
         product='Closed representative cDNA plus possible unreacted classes')
    b.op('rca_primer_anneal', 'Hybridize the RCA primer to the circularized cDNA preparation',
         kind=S.HYBRIDIZATION, ins=((out[5], R.STRUCTURAL),),
         product='Primed circularized preparation; complete occupancy remains unresolved', state=circle)
    rcapol=g.product('rca_polymerase','Phi29 DNA polymerase from the RCA inventory',K.CATALYST);rcant=g.product('rca_nucleotides','NucleotidefunctionalcomponentofSAMEactualRCAinventory; composition/doseunassigned',K.MOLECULAR)
    g.react('rca_components','Copresentfunctionalcomponents ofaggregateRCAinventory, notnewstocks/premixorphysicalseparation',S.GENERIC,((out[4],R.TEMPLATE),),(rcapol,rcant),changes_molecule=False)
    b.op('rca','Copy the cDNA circle into tandem repeats',kind=S.EXTENSION,
         ins=((rcapol,R.CATALYST),(rcant,R.STRUCTURAL)),
         product='Gel-bound cDNA repeat products',state=optical_repeat())
    b.op('crosslink_amplicons', 'Cross-link the aminoallyl-modified RCA products',
         kind=S.CROSS_LINKING,
         ins=(b.cond('amplicon_crosslinker', 'Source BS(PEG)9 cross-linking treatment'),),
         product='Cross-linked RCA products in gel; occupied cross-links unresolved', state=b.x.state)
    b.op('quench_crosslinks', 'Quench the amplicon cross-linking reaction',
         kind=S.QUENCHING, ins=(b.cond('tris_quench', 'Source Tris quench'),),
         product='Quenched gel-bound amplicon preparation', state=b.x.state)
    primer_scene = Scene()
    for offset, sequence in enumerate(OPTICAL_PRIMERS):
        primer_scene.strand(f'Optical primer offset {offset}', [Segment(f'Primer N minus {offset}', sequence)], mod5='P')
    b.op('anneal_sequencing_primer', 'Anneal an offset primer on the gel-bound repeat',
         kind=S.HYBRIDIZATION,
         ins=(b.stock('in_situ_oligos', 'Five phosphorylated sequencing primers of the selected mouse RT family', K.OLIGO, state=primer_scene),),
         product='Gel-bound amplicons after sequencing-primer annealing', state=optical_repeat(anneal=True))
    probes = Scene()
    probes.strand('Fluorescent SOLiD probe', [role('SOLiD probe pool (sequences not printed)')], mod3='OH')
    ligation_supplies = (
        b.stock('solid_probes', 'Source fluorescent SOLiD probe supply (commercial SOLiD probe pool; ExSeq does not print the probe polymers or a per-round allocation)',
                K.OLIGO, state=probes),
        b.stock('in_situ_other', 'Source T4 DNA ligase supply for SOLiD probe ligation (per-round amount not stated)', K.CATALYST, R.CATALYST),
    )
    first_ligated = optical_repeat(anneal=True, sealed=True)
    b.op('ligate_fluorescent_probe', 'Ligate fluorescent sequencing probes',
         kind=S.LIGATION, ins=ligation_supplies, state=first_ligated,
         geometry=AdapterLigationGeometry.known(
             'splinted', optical_repeat(anneal=True, probe=True),
             statement='The ExSeq supplementary Methods place readout at the primer 5′ end. '
                       'The cited FISSEQ chemistry supports ligation to the probe 3′ hydroxyl '
                       'across adjacent contacts on the RCA strand. The drawing represents a '
                       'successful ligation beside the Fig. S5 Nptx1 primer landmark. The commercial probe sequence is open.'),
         product='Fluorescent probe-ligation products retained in the specimen')
    b.op('image_first_ligation', 'Acquire fluorescence images after the first ligation',
         kind=S.GENERIC, product='Same gel specimen after imaging', state=first_ligated)
    cycle_source = 'Published ExSeq Supplementary Methods, Automated in situ sequencing, PDF pages 22–23'
    b.op('solid_dephosphorylate', 'Dephosphorylate before the next cleavage cycle',
         kind=S.DEPHOSPHORYLATION,
         ins=(b.stock('quick_cip', 'Quick CIP for the selected 50 µm specimen',
                      K.CATALYST, R.CATALYST),), source=cycle_source,
         product='Same gel after phosphatase treatment; occupied end populations unresolved')
    b.op('solid_cleave', 'Apply SOLiD cleavage buffers C and B in order',
         kind=S.CHEMICAL_CONVERSION,
         ins=(b.cond('solid_cleave_buffers', 'Sequential SOLiD buffers C then B'),),
         source=cycle_source,
         product='Cleaved probe products and gel-bound templates before washing')
    wash = b.stock('solid_cycle_wash_buffer', 'SOLiD instrument buffer', K.SELECTION, R.SELECTION)
    next_cycle_view = Scene()
    next_cycle_view.strand('Retained gel amplicon', [role('Local RCA template interval')],
                           label='Gel-bound RCA template after the cleavage wash')
    next_cycle_view.note('Retained gel amplicon',
                         'The retained sequencing-primer and probe remnant contacts are unassigned.')
    pre_ligation, free_products = g.product(
        'solid_washed_cleavage', 'Gel-bound material after washing cleavage products',
        K.MOLECULAR, state=next_cycle_view), g.product('solid_cleavage_wash', 'Excluded cleavage wash', K.WASTE)
    g.react('solid_wash_cleavage', 'Wash the specimen after cleavage', S.CLEANUP,
            ((b.x, R.TEMPLATE), wash), (pre_ligation, free_products), source=cycle_source)
    g.discard(free_products, 'Physical wash removes free material from the specimen.')
    b.x = pre_ligation
    b.op('solid_religate', 'Ligate fresh fluorescent probe contributions for the next image',
         kind=S.LIGATION, ins=ligation_supplies, source=cycle_source,
         geometry=AdapterLigationGeometry.unavailable(
             'The first ligation illustrates the local linkage. The new occupied register and '
             'individual cleaved probe structures remain unresolved.',
             pre_ligation.state, g.materials['solid_probes'].state),
         product='New probe ligation products and unbound probe before washing')
    ligated, unbound = g.product(
        'solid_washed_ligation', 'Gel-bound ligation products for imaging',
        K.MOLECULAR), g.product('solid_ligation_wash', 'Excluded ligation wash', K.WASTE)
    g.react('solid_wash_ligation', 'Wash the specimen before imaging', S.CLEANUP,
            ((b.x, R.TEMPLATE), wash), (ligated, unbound), source=cycle_source)
    g.discard(unbound, 'Unbound probe and other wash material leave the selected preparation.')
    b.x = ligated
    b.op('solid_image_next', 'Image the next ligation round', kind=S.GENERIC,
         product='Same gel specimen after imaging', source=cycle_source)
    b.op('in_situ_sequencing', 'Repeat the illustrated cycle and change primer offsets',
         product='Gel specimen after the in-situ sequencing series',
         reason='The Supplementary Methods repeat the cycle three times per primer. '
                'Individual states for all five primer offsets remain unresolved.')
    strip_source = 'Published ExSeq Supplementary Methods, Ex situ sequencing, p. 26'
    b.op('strip_primer', 'Strip the in-situ sequencing primer from the specimen',
         kind=S.GENERIC, ins=(b.cond('strip_solution', 'Source primer strip solution'),),
         product='Specimen in the primer-stripping preparation', source=strip_source)
    stripped = g.product('stripped_specimen', 'Sequenced specimen after instrument-buffer wash',
                         K.MOLECULAR)
    rinse = g.product('strip_rinse', 'Excluded primer-stripping and wash fractions', K.WASTE)
    g.react('wash_stripped_specimen', 'Wash the stripped specimen with instrument buffer',
            S.CLEANUP, ((b.x, R.TEMPLATE), b.cond('strip_wash', 'Source instrument-buffer wash')),
            (stripped, rinse), source=strip_source)
    g.discard(rinse, 'Strip solution and instrument-buffer wash carrying the released sequencing primer; the Supplementary Methods do not report how completely the primer is removed.')
    b.x = stripped
    b.op('digest_hydrogel', 'Digest the hydrogel with sodium meta-periodate',
         kind=S.CHEMICAL_CONVERSION,
         ins=(b.stock('periodate', 'Source sodium meta-periodate'),
              b.cond('gel_digestion_condition', 'Periodate hydrogel digestion conditions')),
         product='Digested hydrogel before mechanical dispersal', source=strip_source)
    b.op('disperse_hydrogel', 'Vortex the digested hydrogel before extracting DNA',
         kind=S.GENERIC, ins=(b.cond('vortex_condition', 'Vortex mixing'),),
         product='Dispersed digested hydrogel containing amplicons',
         changes_molecule=False, source=strip_source)
    interval = optical_landmark()
    recovered_view = Scene()
    recovered_view.strand('amplicon', interval, label='Recovered Nptx1 amplicon interval', repeat_template=True)
    duplex_view = Scene.duplex(interval, label='Nptx1 interval in the recovered amplicon duplex')
    released = g.product('ex_situ_amplicons', 'Purified single-stranded ex-situ amplicons',
                         K.MOLECULAR, state=recovered_view)
    residual = g.product('residual_sample', 'Material outside the recovered amplicon fraction', K.MOLECULAR)
    g.react('extract_amplicons', 'Extract and purify amplicons from the digested hydrogel', S.EXTRACTION,
            ((b.x, R.TEMPLATE), b.stock('elution_supplies', 'Source Genomic DNA Clean & Concentrator',
                                       K.SELECTION, R.SELECTION)), (released, residual))
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             'Recovery and fate of the remaining material are unassigned.'))
    b.x = released
    b.op('second_strand', 'Make duplex DNA from the recovered single-stranded amplicons',
         kind=S.EXTENSION,
         ins=(b.stock('second_strand_supply', 'NEBNext second-strand synthesis supply',
                      K.CATALYST, R.CATALYST),),
         product='Duplex DNA preparation; exact ends unresolved',
         state=duplex_view, source=strip_source)
    clean = g.product('duplex_clean', 'Recovered ex-situ duplex DNA', K.MOLECULAR,
                      state=duplex_view)
    excluded = g.product('duplex_cleanup_waste', 'Excluded duplex DNA purification fractions', K.WASTE)
    g.react('duplex_cleanup', 'Purify the ex-situ duplex DNA', S.CLEANUP,
            ((b.x, R.TEMPLATE), b.stock('duplex_cleanup_supply',
                                       'Source Genomic DNA Clean & Concentrator',
                                       K.SELECTION, R.SELECTION)),
            (clean, excluded))
    g.discard(excluded, 'Excluded purification fractions; composition and yield unresolved')
    b.x = clean
    tagged = xt_gapped_fragment()
    b.op('tagment', 'Transfer Nextera XT arms at opposite 5′ ends', kind=S.TAGMENTATION,
         ins=(b.stock('xt_adapter', 'Named Nextera XT adapter-arm family', K.ADAPTER, state=xt_loaded_stock()),
              b.stock('xt_transposase', 'Nextera XT transposase component', K.CATALYST, R.CATALYST)),
         product='Representative Nptx1 fragment with both recessed 3′ ends', state=tagged)
    b.op('xt_neutralize', 'Neutralize the Nextera XT tagmentation reaction', kind=S.QUENCHING,
         ins=(b.cond('xt_neutralization_supply', 'Nextera XT Neutralize Tagment Buffer'),),
         product='Quenched tagmentation mixture', state=tagged)
    pcr_mix = g.input('xt_pcr_reference_mix', 'Reference Nextera XT PCR Master Mix',
                      K.MOLECULAR, inferred=True, source=XT_GUIDE)
    pcr_enzyme = g.product('xt_pcr_enzyme', 'Polymerase from that reference mix', K.CATALYST, inferred=True)
    pcr_nucleotides = g.product('xt_pcr_nucleotides', 'Other molecular contributions of that mix',
                                K.MOLECULAR, inferred=True)
    g.react('xt_pcr_inventory', 'Identify the shared reference PCR stock contributions',
            S.GENERIC, ((pcr_mix, R.TEMPLATE),), (pcr_enzyme, pcr_nucleotides),
            changes_molecule=False, source=XT_GUIDE)
    g.declare_reviewed_scope((pcr_mix.id, 'xt_pcr_inventory'), XT_GUIDE)
    forward, _ = b.stock('index_forward', 'Nextera XT forward index-primer family', K.OLIGO, state=XT_I5)
    reverse, _ = b.stock('index_reverse', 'Nextera XT reverse index-primer family', K.OLIGO, state=XT_I7)
    filled = g.product('xt_filled', 'Nextera XT fragment with gap-filled adapter arms', K.MOLECULAR,
                       state=Scene.duplex(list(XT_FILLED), label=XT_FILLED.name), chemical_state=XT_FILLED)
    g.react('xt_fill', 'Fill both recessed adapter ends in the indexing PCR mix', S.EXTENSION,
            ((b.x, R.TEMPLATE), (pcr_enzyme, R.CATALYST), (pcr_nucleotides, R.STRUCTURAL)),
            (filled,), source=XT_GUIDE)
    b.x = filled
    geometry = PCRGeometry.exact(
        XT_FILLED, PCRPrimer(XT_I5.name, XT_I5.top(), len(nx.S5), inferred=True),
        PCRPrimer(XT_I7.name, XT_I7.top(), len(nx.S7), inferred=True),
        statement='The named XT PCR families contact opposite adapter arms and add P5 and P7.',
        amplicon_id='ex_situ_library_product',
    )
    b.op('ex_situ_library', 'Add P5 and P7 by Nextera XT indexing PCR', kind=S.PCR,
         ins=((pcr_enzyme, R.CATALYST), (pcr_nucleotides, R.STRUCTURAL),
              (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL)), geometry=geometry,
         product='Indexed ex-situ sequencing library', source=XT_SOURCE,
         state=Scene.duplex(list(EX_SITU_LIBRARY), label=EX_SITU_LIBRARY.name),
         chemical_state=EX_SITU_LIBRARY)
    g.declare_reviewed_scope(('xt_fill',), XT_GUIDE)
    cleanup_source = ('Illumina Nextera XT 15031942 v03, Clean Up Libraries pp. 9–10; '
                      'study-specific cleanup settings remain unassigned')
    final_beads = g.input('xt_cleanup_beads', 'AMPure XP in the period Nextera XT guide',
                          K.SELECTION, inferred=True, source=cleanup_source)
    purified = g.product('xt_purified', 'Library recovered after guide-qualified post-PCR cleanup',
                          K.MOLECULAR, state=b.x.state, inferred=True, source=cleanup_source)
    waste = g.product('xt_cleanup_waste', 'Excluded bead cleanup fractions', K.WASTE)
    g.react('xt_cleanup', 'INFERRED — recover the indexed library by bead cleanup',
            S.CLEANUP, ((b.x, R.TEMPLATE), (final_beads, R.SELECTION)),
            (purified, waste), source=cleanup_source)
    g.discard(waste, 'The guide separates these fractions during magnetic cleanup.')
    b.x = purified
    g.declare_reviewed_scope(('xt_cleanup_beads', 'xt_cleanup'), cleanup_source)
    selected = g.product('selected_loading', 'Selected ex-situ sequencing aliquot; amount unassigned',
                         K.MOLECULAR, state=b.x.state)
    remainder = g.product('loading_remainder', 'Untransferred ex-situ library stock; fate unassigned',
                          K.MOLECULAR, state=b.x.state)
    g.react('loading_allocate', 'Allocate part of the purified ex-situ library for sequencing',
            S.SPLIT, ((b.x, R.TEMPLATE),), (selected, remainder))
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Untransferred sequencing stock retained.'))
    run_source = "Alon et al., published supplementary Methods, Ex situ sequencing, p. 12"
    platform = g.input('nextseq_mid_output', 'Illumina NextSeq with NSQ 500 Mid Output Kit v2',
                       K.CONDITION, source=run_source)
    lib = g.product('library', 'Selected ex-situ library for NextSeq 500', K.LIBRARY,
                    state=selected.state)
    g.react('load', 'Submit the 50 µm slice library for the reported paired-end run',
            S.GENERIC, ((selected, R.TEMPLATE),(platform, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source,
            reason='The separate 15 µm slice library used the MiSeq v3 reagent kit.')
    g.declare_reviewed_scope((platform.id,), run_source)
    g.sequence(lib, SequencingPlan(
        library=EX_SITU_LIBRARY, primers=(sp.NEXTERA['R1'], sp.NEXTERA['R2']),
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        limitation='The 50 µm mouse hippocampal slice used NextSeq 500 Mid Output v2. '
                   'The detected transcript interval is from Fig. S5. Selected index members, index read acquisition and exact fragment cuts remain open.',
    ))
    g.add_source_item(SourceItem('source_scope',AUTHORITY,'Mainarticle-supporteduntargetedpreparationonly. ActualLabelX/unchargedreembed/passivationandampliconrecoveryboundariessupportidentitybeyondphysicalresolution/software. Supplementary Methods support the selected 50 µm specimen RT primer.'))
    g.add_source_item(SourceItem('computational_matching','SourceFig1C/MethodsSummaryusesrecoveredampliconsequenceasdictionaryanduniquematchesin-situreads.','Matching/segmentation/barcode-likeendogenoussequenceidentificationarecomputational, notnewwetligation or syntheticUMIinstallation.'))
    reviewed_inventory(g)
    g.declare_reviewed_scope(
        ('xt_neutralize', 'xt_neutralization_supply'),
        'Illumina Nextera XT Product Documentation 15031942 v07, p. 12, Tagment Genomic DNA. '
        'The vendor workflow neutralizes the active transposome before PCR. The ExSeq supplement names '
        'Nextera XT but leaves the historical guide revision and quench implementation unassigned.')
    return g

def selftest():
    from checks import Check,Source,have
    from presentation_audit import sequencing_end_problems
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('LabelXbeforegel',g.steps['polymerize'].inputs[0].material,'labelx_product')
    c('Reembedafterexpansion',g.steps['reembed'].inputs[0].material,'expand_product')
    c('RT uses the PBS-washed gel after endogenous DNA digestion',
      g.steps['reverse_transcribe'].inputs[0].material, 'dnase_washed_gel')
    c('RNA removal and size restriction follow cDNA anchoring',
      g.steps['size_restrict'].inputs[0].material, 'anchor_cdna_product')
    c('RCA uses the pre-annealed primer preparation',
      g.steps['rca'].inputs[0].material, 'rca_primer_anneal_product')
    c('Selected mouse-slice RT primer appears in the RT reaction',
      g.materials[g.steps['reverse_transcribe'].inputs[1].material].state, rt_state())
    c('Circularization uses gel rinsed after size processing',
      g.steps['circularize'].inputs[0].material, 'pre_circle_cdna')
    c('RCAcatalystfromsameaggregateinventory',g.producer_of('rca_polymerase').id,'rca_components')
    c('RCAnucleotidescontributewithoutfreshsecondstock',any(i.material=='rca_nucleotides' and i.role==R.STRUCTURAL for i in g.steps['rca'].inputs),True)
    c('Primer stripping follows optical sequencing',
      g.steps['strip_primer'].inputs[0].material, 'in_situ_sequencing_product')
    c('Amplicon recovery follows dispersal of the digested hydrogel',
      (g.steps['disperse_hydrogel'].inputs[0].material, g.steps['extract_amplicons'].inputs[0].material),
      ('digest_hydrogel_product', 'disperse_hydrogel_product'))
    c('Residualgelnotautomaticallydiscarded',g.terminals['residual_sample'].disposition,Disposition.UNRESOLVED)
    c('Second-strand synthesis uses the recovered amplicons',
      g.steps['second_strand'].inputs[0].material, 'ex_situ_amplicons')
    c('Neutralization follows tagmentation',
      g.steps['xt_neutralize'].inputs[0].material, 'tagment_product')
    c('Gap fill uses the neutralized fragments',
      g.steps['xt_fill'].inputs[0].material, 'xt_neutralize_product')
    c('Index PCR uses the gap-filled fragments',
      g.steps['ex_situ_library'].inputs[0].material, 'xt_filled')
    c('Finalloadingallocationretainsstock',g.terminals['loading_remainder'].disposition,Disposition.UNRESOLVED)
    c('Both loading fractions and the submitted aliquot retain the purified library view',
      tuple(g.materials[material].state for material in
            ('selected_loading', 'loading_remainder', 'library')),
      (g.materials['xt_purified'].state,) * 3)
    c('OpticalreadoutnotphysicalQCaliquot',any(t.disposition==Disposition.QC for t in g.terminals.values()),False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'3a64da_132e82c78d884323a15c487cb07fbf01.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1126/science.aax2656')):
        t=''.join(p.read_text().split());c('Printedpublishedidentity','Science371,eaax2656(2021)'in t,True);c('Actualunchargedreembedding','re-embeddingtheminunchargedgels'in t,True);c('ActualLabelXsource','RNAanchoringreagentLabelX'in t,True)
    c('The Fig. S5 reconstructed cDNA has 95 bases beyond the fixed RT arm',
      sum(part.length_bp or len(part) for part in selected_cdna()) - len(RT_FIXED_ARM), 95)
    c('The printed protected RCA primer complements the known RT arm',
      RCA_PRIMER_ORDER.replace('*', ''), revcomp(RT_FIXED_ARM))
    workbook=sources_root()/Path(__file__).resolve().parents[1].name/'NIHMS1670746-supplement-Supp_Tables.xlsx.txt'
    if have(c,Source(workbook,'EMBL-EBI S-EPMC7900882 Table S1'),label='Recovered optical primer list'):
        listed=tuple(line.rsplit('\t',1)[-1].replace('/5phos/','').strip()
                     for line in workbook.read_text().splitlines() if line.startswith(f'/5phos/{RT_FIXED_ARM}'))
        c('All selected phosphorylated optical orders match Table S1', listed, OPTICAL_PRIMERS)
    c('The published optical interval and ex-situ termini are supported in the open route',
      sequencing_end_problems(render_page()),[])
    c('All five recovered optical primers have the same 3′ end',
      tuple(primer[-14:] for primer in OPTICAL_PRIMERS), (OPTICAL_PRIMERS[-1],) * 5)
    c('The ex-situ index PCR retains both terminal Illumina arms',
      (EX_SITU_LIBRARY.segments[0].top, EX_SITU_LIBRARY.segments[-1].top), (il.P5, revcomp(il.P7)))
    c('Endpointretainsprimarybiologicalprovenance',any('lacks primary-template provenance' in x for x in g.publication_problems()),False)
    c('Source-mappedpublicationinventory',g.publication_problems(),[])
    g.input('unreviewed_added_stock','Regression-only unreviewed input',K.CONDITION)
    c('Unreviewedadditioncannotautopublish',any('unreviewed_added_stock' in p and 'source-inventory' in p for p in g.publication_problems()),True);c.report()

def library_walkthrough(graph, beginning, transitions):
    from chemdraw import Workflow

    states = graph.materials
    initial = states[beginning]
    rows = initial.state.rows
    workflow = Workflow(MolecularState(initial.label, tuple(rows() if callable(rows) else rows)), track_graph=False)
    for material, title in transitions:
        workflow.react(title, states[material].state.rows())
    return workflow


PAGE_FILE = 'exseq.html'
def render_page():
    from chemdraw import panel, workflow_panel
    from page import head, info
    from protocol_views import SequencingReadout, SourceRead, assemble_page, WorkflowSection

    graph = protocol_graph().require_publishable()
    optical = library_walkthrough(graph, 'cdna', (
        ('size_restrict_product', 'Anchor cDNA, restrict its length and remove RNA'),
        ('circularize_product', 'Close the recovered single-stranded cDNA in the gel'),
        ('rca_product', 'Copy the circle into repeated cDNA'),
        ('anneal_sequencing_primer_product', 'Hybridize the optical primer on the Nptx1 repeat'),
    ))
    ex_situ = library_walkthrough(graph, 'ex_situ_amplicons', (
        ('second_strand_product', 'Copy the recovered strands into duplex DNA'),
        ('tagment_product', 'Transfer the two Nextera XT arms'),
        ('xt_filled', 'Fill both recessed adapter ends in the indexing PCR mix'),
        ('ex_situ_library_product', 'Index and amplify the ex-situ sequencing library'),
        ('xt_purified', 'Recover the indexed library by bead cleanup'),
    ))
    plan = graph.sequencing['library']
    reads = tuple(SourceRead(role, plan.read_lengths[role], 'Recovered transcript-derived amplicon sequence', 'include')
                  for role in plan.acquired_roles)
    return assemble_page(graph, [
        head('ExSeq — expansion sequencing'),
        '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>ExSeq</h1>',
        info('Untargeted ExSeq of endogenous RNA in a 50 µm mouse hippocampal slice. '
             '<a href="https://doi.org/10.1126/science.aax2656">Alon et al.</a>.'),
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>Make and image repeated cDNA in the gel</h2>',
        '<p>Copying the cDNA circle retains the RT-derived primer site in each repeat. A fluorescent '
        'probe ligates beside the bound optical primer. Imaging records its color at the gel position.</p>',
        workflow_panel(optical),
        '<h2>Prepare the recovered cDNA for ex-situ sequencing</h2>',
        '<p>After imaging, the gel is digested and the amplicons recovered. The copied duplex '
        'receives the Nextera XT arms before the final indexing PCR.</p>',
        workflow_panel(ex_situ),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<h3>In situ optical read</h3>',
        '<p>Figure 1B presents 17 imaging rounds for the selected specimen. Figure S5 uses '
        'the primer’s first three 5′ bases and 17 adjacent amplicon bases to construct the matching '
        'interval. The five phosphorylated offset primers are listed below.</p>',
        panel(graph.materials['anneal_sequencing_primer_product'].state.rows(),
              caption='Nptx1 internal repeat interval used for optical sequence matching'),
        '<h3>Ex-situ paired reads</h3>',
        SequencingReadout(
            'library', caption='Representative Nextera XT library with known terminal adapters',
            reads=reads, label_segments=False,
        ).render_library(graph),
        '</section>',
        '<details><summary>Optical and RCA primer orders</summary><seq>',
        f'<p>RCA primer 5′-{RCA_PRIMER_ORDER}-3′. * marks a phosphorothioate linkage.</p>',
        *(f'<p>Primer N{("−" + str(offset)) if offset else ""} /5phos/{sequence}</p>'
          for offset, sequence in enumerate(OPTICAL_PRIMERS)),
        '</seq></details>',
        '<details><summary>Gel preparation, ligation cycles and amplicon recovery</summary>',
        WorkflowSection('Untargeted 50 µm slice and ex-situ library'), '</details>',
        '<details><summary>Preparation scope and source notes</summary>',
        '<p>The selected untargeted slice is anchored with LabelX, expanded and passivated. '
        'The figure supplies one reconstructed cDNA boundary and a matching interval. '
        'Other amplicon sequences and their preparation-specific junctions vary.</p>',
        f'<p><a href="{SUPPLEMENT}">Published supplementary Methods</a> · '
        '<a href="01_exseq.html">Research notes</a></p>',
        '</details>',
        '</div>',
    ])

if __name__=='__main__':selftest()
