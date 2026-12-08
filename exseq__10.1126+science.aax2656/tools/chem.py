"""Published-main-qualified ExSeq page; detailed preparation remains unresolved."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,SourceCoverage
from chemdraw import Construct, MolecularState, Scene, Segment
from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry, circularize_ssdna
from pcr import PCRGeometry
from protocol_model import molecule, role

SUPPLEMENT = 'https://synthneuro.org/wp-content/uploads/2021/08/21-01-alon-FULL.pdf'
AUTHORITY = ('Published Science 371, eaax2656 (29 January 2021), Figure 1 and '
             'supplementary Methods for the 50 µm mouse hippocampal specimen.')
RT_FIXED_ARM = 'TCTCGGGAACGCTGAAGA'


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


def solid_contact(*, probe=False, sealed=False):
    """Regional SOLiD geometry with symbolic footprints and no sample register."""
    primer = Segment('Sequencing primer footprint', 'N' * 12, placeholder=True)
    reporter = Segment('Fluorescent probe footprint', 'N' * 8, placeholder=True)
    primer_site = Segment('Complementary primer site', primer.bottom_text(), placeholder=True)
    probe_site = Segment('Adjacent probe site', reporter.bottom_text(), placeholder=True)
    scene = Scene()
    scene.strand('RCA template', [primer_site, probe_site], label='Local gel-bound RCA template')
    if sealed:
        scene.anneal('Ligation product', [reporter, primer], to='RCA template',
                     pair=(primer.name, primer_site.name))
        scene.junction('Ligation product', reporter.name, primer.name, 'Sealed probe–primer junction')
    else:
        scene.anneal('Sequencing primer', [primer], to='RCA template',
                     pair=(primer.name, primer_site.name), mod5='P')
        if probe:
            scene.anneal('Fluorescent probe', [reporter], to='RCA template',
                         pair=(reporter.name, probe_site.name), mod3='OH')
            scene.ligation_end('Sequencing primer', primer.name, kind='splinted',
                               polarity='5-prime', owner='substrate', text='Primer 5′ phosphate')
            scene.ligation_end('Fluorescent probe', reporter.name, kind='splinted',
                               polarity='3-prime', text='Probe 3′ hydroxyl')
    scene.note('RCA template', 'Symbolic local footprints; sequences, lengths and specimen register are unassigned.')
    return scene


class B:
    def __init__(self):
        self.g=ProtocolGraph('ExSeq selecteduntargeted expandedRNA→in-situ/ex-situreadout',authority=AUTHORITY,representation='published_instance');self.x=self.g.input('source','Sourceintactbiologicaltissue withnativeRNA; selecteduntargetedworkflow, sample-specificconditionsunassembled',K.BIOLOGICAL,primary=True)
    def stock(self,k,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(k,label,kind,**kw),role)
    def cond(self,k,label):return self.stock(k,label,K.CONDITION,R.CONDITION)
    def op(self,k,label,kind=S.MAGIC,ins=(),product='Actualsourcepreparation; wholeoccupiedmolecules/conditions/yieldunassembled',state=None,**kw):
        y=self.g.product(k+'_product',product,K.MOLECULAR,state=state)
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
    g.declare_reviewed_scope(READOUT_SCOPE,'SamepublishedMethodsSummary/actualFig1C: opticalin-situreadout thenphysicalampliconrecovery/ex-situIlluminaresequencing. The supplementary Ex situ sequencing section reports NextSeq 500 paired-end 2 × 150 for this specimen. Whole finishing molecules and stock packaging remain unassembled; no physicaloperationsinferredfromcomputationalmatching.')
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
    out=[g.product(k, label, kind, state=rt_state() if k == 'rt_primer' else None) for k, kind, label, role in specs];g.react('library_components','Functionalinventorybookkeeping; notphysicalseparation/premixorclaimoffreshduplicateadditions',S.GENERIC,((inv,R.TEMPLATE),),tuple(out),changes_molecule=False)
    g.react('reverse_transcribe','Reverse transcribe endogenous RNA in the expanded, passivated 50 µm mouse slice',S.REVERSE_TRANSCRIPTION,((b.x,R.TEMPLATE),(out[0],R.STRUCTURAL),(out[1],R.CATALYST),(out[2],R.STRUCTURAL)),(g.product('cdna','Linear cDNA with the primer-derived arm and a variable copied tract',K.MOLECULAR, state=rt_state(copied=True)),));b.x=g.materials['cdna']
    b.op('anchor_cdna', 'Anchor aminoallyl-modified cDNA in the gel after reverse transcription',
         kind=S.CROSS_LINKING,
         ins=(b.cond('cdna_fixative', 'Source formaldehyde post-fixation for the 50 µm specimen'),),
         product='Gel-retained cDNA preparation; occupied cross-links unresolved')
    processed_body = Construct((role('selected size-restricted cDNA; termini unassigned'),))
    processed_view = molecule('Size-restricted single-stranded cDNA in the gel', tuple(processed_body))
    b.op('size_restrict', 'Remove RNA and restrict cDNA fragment length in the same treatment',
         kind=S.DIGESTION,
         ins=(b.stock('size_supplies', 'Source Endonuclease V', K.CATALYST, R.CATALYST),
              b.stock('rna_digestion_supplies', 'Source RNase blend and RNase H',
                      K.CATALYST, R.CATALYST)),
         product='Size-restricted single-stranded cDNA preparation; exact occupied strands and ends unresolved',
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
                       'The drawing shows the selected closed class with the junction bases unassigned.'),
         product='Circularized cDNA preparation including unresolved unreacted classes')
    b.op('rca_primer_anneal', 'Hybridize the RCA primer to the circularized cDNA preparation',
         kind=S.HYBRIDIZATION, ins=((out[5], R.STRUCTURAL),),
         product='Primed circularized preparation; occupied primer–template geometry unresolved')
    rcapol=g.product('rca_polymerase','Phi29 DNA polymerase from the RCA inventory',K.CATALYST);rcant=g.product('rca_nucleotides','NucleotidefunctionalcomponentofSAMEactualRCAinventory; composition/doseunassigned',K.MOLECULAR)
    g.react('rca_components','Copresentfunctionalcomponents ofaggregateRCAinventory, notnewstocks/premixorphysicalseparation',S.GENERIC,((out[4],R.TEMPLATE),),(rcapol,rcant),changes_molecule=False)
    b.op('rca','SourceinsituRCAofcDNAcircles',kind=S.EXTENSION,ins=((rcapol,R.CATALYST),(rcant,R.STRUCTURAL)),product='Actualin-situampliconconcatemerpreparation; wholecircle/primer/repeatsequenceandchemicalmods unassembled')
    b.op('crosslink_amplicons', 'Cross-link the aminoallyl-modified RCA products',
         kind=S.CROSS_LINKING,
         ins=(b.cond('amplicon_crosslinker', 'Source BS(PEG)9 cross-linking treatment'),),
         product='Cross-linked RCA products in gel; occupied cross-links unresolved')
    b.op('quench_crosslinks', 'Quench the amplicon cross-linking reaction',
         kind=S.QUENCHING, ins=(b.cond('tris_quench', 'Source Tris quench'),),
         product='Quenched gel-bound amplicon preparation')
    b.op('anneal_sequencing_primer', 'Anneal one source SOLiD sequencing primer',
         kind=S.HYBRIDIZATION,
         ins=(b.stock('in_situ_oligos', 'Source sequencing-primer family; occupied sites unresolved', K.OLIGO),),
         product='Gel-bound amplicons after sequencing-primer annealing', state=solid_contact())
    probes = Scene()
    probes.strand('Fluorescent SOLiD probe', [role('probe sequence')], mod3='OH')
    ligation_supplies = (
        b.stock('solid_probes', 'Source fluorescent SOLiD probe supply; exact polymers and round allocations unresolved',
                K.OLIGO, state=probes),
        b.stock('in_situ_other', 'Source T4 DNA ligase supply for SOLiD probe ligation; round allocations unresolved', K.CATALYST, R.CATALYST),
    )
    first_ligated = solid_contact(sealed=True)
    b.op('ligate_fluorescent_probe', 'Ligate fluorescent sequencing probes',
         kind=S.LIGATION, ins=ligation_supplies, state=first_ligated,
         geometry=AdapterLigationGeometry.known(
             'splinted', solid_contact(probe=True),
             statement='The ExSeq supplementary Methods place readout at the primer 5′ end. '
                       'The cited FISSEQ chemistry supports ligation to the probe 3′ hydroxyl '
                       'across adjacent contacts on the RCA strand. The drawing represents a '
                       'successful first-round class; individual bases and register are unassigned.'),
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
    g.discard(rinse, 'Discarded wash fractions; completeness of primer removal unresolved')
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
    interval = Segment('Amplicon DNA interval', 'X' * 24, placeholder=True,
                       note='Representative interval; sequence and length vary')
    recovered_view = Scene()
    recovered_view.strand('amplicon', [interval], label='Recovered single-stranded amplicon')
    duplex_view = Scene.duplex([interval], label='Amplicon duplex after second-strand synthesis')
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
    tagged = Scene.duplex(
        [Segment('Tagged fragment with unassembled ends', 'N' * 12, placeholder=True)],
        label='Duplex fragment reference, length unspecified')
    b.op('tagment', 'Fragment and tag the purified duplex DNA with Nextera XT',
         kind=S.TAGMENTATION,
         ins=(b.stock('xt_adapter', 'Adapter component of the named Nextera XT kit', K.ADAPTER),
              b.stock('xt_transposase', 'Transposase component of the same kit', K.CATALYST, R.CATALYST)),
         product='Tagged ex-situ fragments; complete adapter and end geometry unresolved',
         state=tagged)
    b.op('xt_neutralize', 'INFERRED — neutralize the Nextera XT tagmentation reaction',
         kind=S.QUENCHING,
         ins=(b.cond('xt_neutralization_supply', 'Nextera XT Neutralize Tagment Buffer'),),
         product='Quenched tagmentation mixture; fragment ends remain unassembled',
         state=tagged)
    indexed_view = Scene.duplex(
        [Segment('Unassigned amplified library arm', 'N' * 8, placeholder=True),
         *tagged.strands['top'].segs,
         Segment('Unassigned opposite library arm', 'N' * 8, placeholder=True)],
        label='INFERRED — representative indexed ex-situ library duplex')
    indexed_view.note('top', 'The tagged fragment window is retained. The library arms '
                      'and insert widths are schematic; native PCR boundaries remain open.')
    pcr_reference = 'Illumina Nextera XT 15031942 Rev. C, Amplify Libraries, pp. 25–27'
    pcr_mix = g.input('xt_pcr_reference_mix', 'Reference Nextera PCR Master Mix',
                      K.MOLECULAR, inferred=True, source=pcr_reference)
    pcr_enzyme = g.product('xt_pcr_enzyme', 'Polymerase from that reference mix',
                           K.CATALYST, inferred=True)
    pcr_nucleotides = g.product('xt_pcr_nucleotides', 'Other molecular contributions of that mix',
                                K.MOLECULAR, inferred=True)
    g.react('xt_pcr_inventory', 'INFERRED — identify the shared PCR stock contributions',
            S.GENERIC, ((pcr_mix, R.TEMPLATE),), (pcr_enzyme, pcr_nucleotides),
            changes_molecule=False, source=pcr_reference)
    g.declare_reviewed_scope((pcr_mix.id, 'xt_pcr_inventory'), pcr_reference)
    b.op('ex_situ_library', 'Index-amplify the tagged ex-situ fragments',
         kind=S.PCR,
         ins=((pcr_enzyme, R.CATALYST), (pcr_nucleotides, R.STRUCTURAL),
              b.stock('index_forward', 'Forward functional primer class from Nextera XT Index Kit', K.OLIGO),
              b.stock('index_reverse', 'Reverse functional primer class from the same kit', K.OLIGO)),
         geometry=PCRGeometry.unavailable(
             tagged, reason='The source names the index kit; primer sites and selected index members are unresolved.'),
         product='Indexed ex-situ sequencing library; complete molecular species unresolved',
         state=indexed_view)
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
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        limitation='The 50 µm mouse hippocampal slice used NextSeq 500 Mid Output v2. '
                   'Ex-situ adapter bodies, index acquisition and primer landing remain unassigned.',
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
    c('Index PCR uses the neutralized fragments',
      g.steps['ex_situ_library'].inputs[0].material, 'xt_neutralize_product')
    c('Finalloadingallocationretainsstock',g.terminals['loading_remainder'].disposition,Disposition.UNRESOLVED)
    c('Both loading fractions and the submitted aliquot retain the purified library view',
      tuple(g.materials[material].state for material in
            ('selected_loading', 'loading_remainder', 'library')),
      (g.materials['xt_purified'].state,) * 3)
    c('OpticalreadoutnotphysicalQCaliquot',any(t.disposition==Disposition.QC for t in g.terminals.values()),False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'3a64da_132e82c78d884323a15c487cb07fbf01.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1126/science.aax2656')):
        t=''.join(p.read_text().split());c('Printedpublishedidentity','Science371,eaax2656(2021)'in t,True);c('Actualunchargedreembedding','re-embeddingtheminunchargedgels'in t,True);c('ActualLabelXsource','RNAanchoringreagentLabelX'in t,True)
    c('Endpointretainsprimarybiologicalprovenance',any('lacks primary-template provenance' in x for x in g.publication_problems()),False)
    c('Source-mappedpublicationinventory',g.publication_problems(),[])
    g.input('unreviewed_added_stock','Regression-only unreviewed input',K.CONDITION)
    c('Unreviewedadditioncannotautopublish',any('unreviewed_added_stock' in p and 'source-inventory' in p for p in g.publication_problems()),True);c.report()

def library_walkthrough(graph):
    from chemdraw import Workflow

    states = graph.materials
    workflow = Workflow(states['cdna'].state, track_graph=False)
    for material, title in (
        ('size_restrict_product', 'Anchor cDNA, restrict its length and remove RNA'),
        ('circularize_product', 'Close the recovered single-stranded cDNA in the gel'),
        ('ligate_fluorescent_probe_product', 'Amplify the circle and read a local ligation signal'),
        ('ex_situ_amplicons', 'Recover the imaged amplicons from the gel'),
        ('second_strand_product', 'Copy the recovered strands into duplex DNA'),
        ('tagment_product', 'Fragment and tag the ex-situ duplexes'),
        ('ex_situ_library_product', 'Index and amplify the ex-situ sequencing library'),
    ):
        workflow.react(title, states[material].state.rows())
    return workflow


PAGE_FILE = 'exseq.html'
def render_page():
    from chemdraw import panel, workflow_panel
    from page import head, info
    from protocol_views import assemble_page, WorkflowSection
    import seqprimers as sp

    graph = protocol_graph().require_publishable()
    library = graph.materials['library']
    plan = graph.sequencing[library.id]
    return assemble_page(graph, [
        head('ExSeq — expansion sequencing'),
        '<div class="wrap" data-protocol-complete="true"><h1>ExSeq</h1>',
        info('Untargeted ExSeq of a 50 µm mouse hippocampal slice. '
             '<a href="https://doi.org/10.1126/science.aax2656">Alon et al.</a>.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec('Sequencing output', '17 imaging rounds (Fig. 1B)',
                         'In situ SOLiD color-space signal from endogenous cDNA and its gel position', 'include'),
            *(sp.read_spec(role, plan.read_lengths[role],
                           'One mate from recovered amplicon DNA; either mate can contain the in-situ primer landmark',
                           'include')
              for role in plan.acquired_roles),
        ], 'The 50 µm slice used an Illumina NextSeq 500 paired-end run after in-situ imaging. '
           'Adjacent endogenous bases in the longer read are converted to color space '
           'to match the sequence to the imaged punctum.'),
        panel(graph.materials['ligate_fluorescent_probe_product'].state.rows(),
              caption='In situ regional ligation contact. Fluorescence reports a gel-bound '
                      'copy through the adjacent probe and primer. Exact bases remain open.'),
        panel(library.state.rows(), caption='Separate inferred ex-situ library before paired sequencing. '
                                             'Adapter bodies, index acquisition and primer landing remain open.'),
        '<h2>From anchored cDNA to the sequencing library</h2>',
        '<p>The same amplicon population supplies the in situ image series and the '
        'recovered DNA library. Reverse transcription introduces the arm shown at the start.</p>',
        workflow_panel(library_walkthrough(graph)),
        '<details><summary>Full preparation, optical cycles and recovery workflow</summary>',
        WorkflowSection('Untargeted 50 µm slice and ex-situ library'), '</details>',
        '<details><summary>Preparation scope and source notes</summary>',
        '<p>The selected untargeted slice is anchored with LabelX, expanded and passivated. '
        'Exact anchoring adducts and whole hydrogel products remain unassigned. '
        'The article reports cDNA fragmentation to approximately 100 bases before '
        'circularization and RCA. The observed mean was 76 bases. The supplementary '
        'Methods supply the phosphorylated random-octamer primer. The exact processed '
        'ends and circle junction remain unresolved.</p>',
        f'<p><a href="{SUPPLEMENT}">Published supplementary Methods</a> · '
        '<a href="01_exseq.html">Research notes</a></p>',
        '</details>',
        '</div>',
    ])

if __name__=='__main__':selftest()
