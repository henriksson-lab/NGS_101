"""Published2014 SSB-Seq nick-translation/DIG capture branch, private partial model."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from endprep import dA_tail_only, dA_tailed_scene
from illumina import P7,TRUSEQ_READ1
from protocol_graph import (AnnotationSlot, Disposition, InputRole as R, MaterialKind as K,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy,
                            SourceCoverage, SourceItem, StepKind as S, Terminal, DetailView)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from seqprimers import custom
FORWARD=TRUSEQ_READ1[:22]
REVERSE=P7[:22]+'C'  # source terminalC; not a full canonicalP7 or a silent correction.
GENOME_ANALYZER_A = 'GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG'
GENOME_ANALYZER_B = 'ACACTCTTTCCCTACACGACGCTCTTCCGATCT'
AUTHORITY='PublishedPMC4139894main54–72/94–120; originalFigure1aPDFp3. PubMed25056547identity only. No later2018chapter inheritance.'
GENOMIC_READ1 = custom('Read 1', 'Illumina Genomic DNA Sequencing Primer', TRUSEQ_READ1,
                       'Illumina letter of 7 September 2012, p. 10')


def oligo(seq):
    s=Scene();s.strand('primer',[Segment('whole source primer',seq)]);return s


def historical_adapter_reference():
    """Conditional genomic-DNA adapter from Illumina's 7 September 2012 letter, p. 10."""
    arm_a, arm_b = GENOME_ANALYZER_A, GENOME_ANALYZER_B
    stem = max(n for n in range(1, len(arm_a)) if arm_a[:n] == revcomp(arm_b[-n-1:-1]))
    a_core = Segment('A paired stem', arm_a[:stem], inferred=True)
    b_core = Segment('B paired stem', arm_b[-stem-1:-1], inferred=True)
    scene = Scene()
    scene.strand('arm A', [a_core, Segment('A free arm', arm_a[stem:], inferred=True)],
                 label='Historical genomic DNA adapter A', mod5='phosphate')
    scene.anneal('arm B', [Segment('B free arm', arm_b[:-stem-1], inferred=True),
                           b_core, Segment('B terminal dT', arm_b[-1], inferred=True)],
                 to='arm A', pair=(b_core.name, a_core.name),
                 unpaired=('B free arm',),
                 label='Historical genomic DNA adapter B')
    scene.overhang('arm B', 'B terminal dT', polarity='3-prime')
    scene.mark('arm A', 'A free arm', 'Unpaired arm')
    scene.mark('arm B', 'B free arm', 'Unpaired arm')
    reference = Construct([
        Segment('Candidate adapter B', arm_b, inferred=True),
        Segment('Genomic insert', 'N' * 24, placeholder=True),
        Segment('Added dA', 'A', inferred=True),
        Segment('Candidate adapter A', arm_a, inferred=True),
    ])
    reason = 'Conditional historical genomic DNA stock and the exact printed SSB-Seq primers.'
    first = PrimerExtension(reference, Construct([Segment('Study RV23', REVERSE)]),
                            len(REVERSE), reason)
    second = PrimerExtension(first.product(), Construct([Segment('Study FW22', FORWARD)]),
                             len(FORWARD), reason)
    return scene, first, second


ADAPTER_KIT = ('Illumina Genomic DNA Sample Prep adapter oligo mix, sequences from the '
               'Illumina letter of 7 September 2012, p. 10')


def adapter_parts():
    """Inferred genomic DNA adapter strands split at the computed 12-base stem."""
    arm_a, arm_b = GENOME_ANALYZER_A, GENOME_ANALYZER_B
    stem = max(n for n in range(1, len(arm_a)) if arm_a[:n] == revcomp(arm_b[-n-1:-1]))
    return (Segment('Adapter B free arm', arm_b[:-stem-1], inferred=True),
            Segment('Adapter B paired stem', arm_b[-stem-1:-1], inferred=True),
            Segment('Adapter B 3′ dT', arm_b[-1], inferred=True),
            Segment('Adapter A paired stem', arm_a[:stem], inferred=True),
            Segment('Adapter A free arm', arm_a[stem:], inferred=True))


def adapter_scene():
    b_arm, b_core, b_tail, a_core, a_arm = adapter_parts()
    scene = Scene()
    scene.strand('B', (b_arm, b_core, b_tail), label='INFERRED — genomic DNA adapter B')
    scene.anneal('A', (a_core, a_arm), to='B', pair=(a_core.name, b_core.name),
                 label='INFERRED — genomic DNA adapter A', mod5='P',
                 unpaired=(b_arm.name, a_arm.name))
    scene.overhang('B', b_tail.name, polarity='3-prime', owner='adapter')
    return scene


def ligated_fragment(insert, opposite):
    b_arm, b_core, b_tail, a_core, a_arm = adapter_parts()
    tail = Segment('Genomic 3′ dA', 'A', inferred=True)
    scene = Scene()
    scene.strand('top', (b_arm, b_core, b_tail, insert, tail, a_core, a_arm),
                 label='INFERRED — adapter-ligated strand')
    scene.anneal('bottom', (b_arm, b_core, b_tail, opposite, tail, a_core, a_arm),
                 to='top', pair=(opposite.name, insert.name),
                 label='INFERRED — complementary adapter-ligated strand',
                 unpaired=(b_arm.name, a_arm.name))
    for strand, body in (('top', insert), ('bottom', opposite)):
        scene.junction(strand, b_tail.name, body.name)
        scene.junction(strand, tail.name, a_core.name)
    return scene


def protocol_graph():
    g=ProtocolGraph('SSB-Seq2014 selected DIG branch',authority=AUTHORITY,representation='published_instance')
    x=g.input('cells','SourceHCT1168x10^7cells; cultureDMEM/10percentFCS outside selected molecular boundary',K.BIOLOGICAL,primary=True)
    def inp(k,label,kind=K.CONDITION,role=R.CONDITION,**kw):return(g.input(k,label,kind,**kw),role)
    def op(k,label,kind,inputs=(),product='Source mixture including incomplete/off-target/unreacted classes; recovery/carryover unassigned',state=None,**kw):
        nonlocal x
        y=g.product(k+'_product',product,K.MOLECULAR,state=state)
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);x=y
    def clean(k,label):
        nonlocal x
        y=g.product(k+'_kept','Actual source retained workup fraction; no perfect purification assumed',K.MOLECULAR,state=x.state);w=g.product(k+'_removed','Actual separated workup fractions',K.WASTE)
        g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),inp(k+'_conditions',label)),(y,w));g.discard(w,'Source removed fractions, molecular recovery/carryover unassigned');x=y
    def recover_gel_band(key, gel_label, band_label, extraction_label):
        nonlocal x
        source = 'Published PMC4139894 section 3.5, library preparation'
        gel = g.input(key + '_matrix', gel_label, K.SELECTION, source=source)
        band = g.product(key + '_band', band_label, K.MOLECULAR, state=x.state)
        excluded = g.product(key + '_excluded', 'Excluded gel regions and fragments', K.WASTE)
        g.react(key + '_excise', f'Excise {band_label}', S.SELECTION,
                ((x, R.TEMPLATE), (gel, R.SELECTION)), (band, excluded),
                changes_molecule=False, source=source)
        g.discard(excluded, 'Gel regions outside the selected band.')
        extraction = g.input(key + '_extraction', extraction_label, K.SELECTION, source=source)
        eluate = g.product(key + '_kept', 'DNA eluate recovered from the excised region',
                           K.MOLECULAR, state=band.state)
        waste = g.product(key + '_extraction_waste', 'Residual gel and extraction fractions', K.WASTE)
        g.react(key, 'Extract the DNA from the excised gel region', S.CLEANUP,
                ((band, R.TEMPLATE), (extraction, R.SELECTION)), (eluate, waste),
                changes_molecule=False, source=source)
        g.discard(waste, 'Residual gel and excluded extraction material.')
        x = eluate

    def split(k,label,branches):
        nonlocal x
        yy = tuple(g.product(k + '_' + name, desc, K.QC if disp is Disposition.QC else K.MOLECULAR,
                             state=x.state) for name, desc, disp in branches)
        g.react(k, label, S.SPLIT, ((x, R.TEMPLATE),), yy)
        for y,(_,desc,disp)in zip(yy,branches):
            if disp is not None:g.mark_terminal(Terminal(y.id,disp,desc))
        x=yy[0];return yy
    op('etoposide','Etoposide treatment of HCT116 cells as reported in Methods §3.1',S.CHEMICAL_CONVERSION,(inp('etoposide_condition','Sourceetoposidetreatment; actual accessibleTop2associatedbreakclasses unassembled'),),product='Source treatedcells; heterogeneous DNA/protein complexes, not a pure set of all genomic SSBs')
    clean('cell_wash','SourcetwiceicecoldPBS')
    op('lyse', 'Lyse the washed cells in SDS buffer', S.GENERIC,
       (inp('lysis_conditions', '10 mL of 10 mM Tris pH 8, 100 mM EDTA and 0.5% SDS'),),
       product='Whole-cell lysate before proteinase digestion')
    op('pk1','Source200ugmlProteinaseK52Covernight',S.DEPROTEINIZATION,(inp('pk1_enzyme','SourceRocheProteinaseK',K.CATALYST,R.CATALYST),inp('pk1_conditions','Source52Covernight')))
    clean('extract1', 'Recover the aqueous fraction after two phenol extractions and one '
          'phenol–chloroform extraction')
    clean('precipitate1', 'Precipitate recovered DNA with ethanol and 2 M ammonium acetate')
    op('rnase','Source5ugpancreaticRNase37C1h',S.DIGESTION,(inp('rnase_enzyme','SourceRochepancreaticRNase',K.CATALYST,R.CATALYST),inp('rnase_conditions','Source37C1h')))
    op('pk2','Sourceadjust.5percentSDS/200ugmlProteinaseK55C1h',S.DEPROTEINIZATION,(inp('pk2_enzyme','SourceRocheProteinaseK secondactualaddition',K.CATALYST,R.CATALYST),inp('pk2_conditions','Source.5percentSDS55C1h')))
    clean('extract2', 'Recover the aqueous fraction after two phenol extractions')
    clean('precipitate2', 'Precipitate DNA with ethanol and 2 M ammonium acetate')
    op('resuspend_dna', 'Resuspend the DNA pellet in TE', S.GENERIC,
       (inp('resuspension_conditions', '1 mL TE, 12 h at room temperature with gentle rotation'),),
       product='Recovered high-molecular-weight DNA stock')
    split('qc','Actualgel/NanoDropmeasurements separate fromproductionDNAstock',[('production','RetainedsourceHMWDNAstock',None),('gel','ActualgelsizeQCaliquot; amountunassigned',Disposition.QC),('nanodrop','ActualNanoDropND1000QCaliquot; amountunassigned',Disposition.QC)])
    split('label_input','Selectsource500ugDNAforDIGlabelreaction; controlreaction separate',[('selected','Source500ugDIG-branchDNA',None),('stock','UntransferredHMWDNAstock, mass/fateunassigned',Disposition.UNRESOLVED)])
    op('nick_translation','Source1000U E.coliDNApolI16C40s withDIG/chainterminatornucleotides',S.EXTENSION,
       (inp('pol1','SourceNEBE.coliDNApolymeraseI',K.CATALYST,R.CATALYST),inp('canonical_nts','Source200uM dATP/dGTP/dCTP; printed per-base/total convention unassigned',K.MOLECULAR,R.STRUCTURAL),inp('dig_dutp','Source20uMDigoxigenin11dUTP, covalentnucleotide label',K.MOLECULAR,R.STRUCTURAL),inp('dd_nts','Source117uM ddATP/ddGTP/ddCTP, actualchainterminators; printed per-base/total convention unassigned',K.MOLECULAR,R.STRUCTURAL),inp('nick_conditions','Source16C40s, fullbuffer/unreactedfractionsunassembled')),
       product='SourceDNApopulations with DIG-labelled patches/dd-terminated and unreacted molecules; exact product ends/polymers unassembled')
    op('stop_label','Source50uMEDTAstop; retain sourceunit literal',S.QUENCHING,(inp('stop_conditions','Source50uMEDTA'),))
    clean('label_clean','Sourcephenol then2xethanolprecipitation with2.5Mammoniumacetate')
    op('sonicate','SourceBioruptor30x30smedium/30siceintervals; mean200–400bp',S.FRAGMENTATION,(inp('sonication','SourceBioruptor physicalfragmentation'),))
    op('anti_dig','Source10ugantiDIGovernight4Cgentlerotation',S.BINDING,(inp('anti_dig_ab','SourceRocheantiDigoxigenin antibody, physicalboundcomponent',K.SELECTION,R.SELECTION),))
    op('protein_g','Source60ulProteinGSepharose4h4C',S.BINDING,(inp('protein_g_beads','SourceRocheProteinGSepharose physicalcapturematerial',K.SELECTION,R.SELECTION),))
    clean('capture_wash','Sourcebeadretention:1xPBS/3xNP40buffer/2xTE;10minagitate+1500g4minperwash; resuspend200ulTE')
    body = Construct([Segment('Unknown duplex insert', 'XXXX', placeholder=True,
                              note='Schematic region; sequence and length unassigned')])
    recovered = Scene.duplex(tuple(body), label='Representative DIG-enriched duplex interior')
    recovered.note('top', 'Physical terminal geometry and the positions of DIG-labelled patches are unresolved.')
    op('release','Source.5percentSDS/200ugmlProteinaseK65Covernight',S.DEPROTEINIZATION,
       (inp('release_pk','SourceProteinaseKactualaddition',K.CATALYST,R.CATALYST),
        inp('release_conditions','SourceSDS65Covernight')), state=recovered)
    clean('capture_dna','SourceQIAquickPCRpurification/quantify; exactmanufacturerinternalstocks unassembled')
    blunt = Scene.duplex(tuple(body), label='Selected blunt end-repaired duplex', mod5='p', mod3='OH')
    blunt.strands['top'].mod5 = 'p'
    blunt.strands['top'].mod3 = 'OH'
    op('end_repair','SourceEpicentreENDRepair45minRT',S.END_REPAIR,(inp('end_enzyme','Source1ulT4DNApolymerase+T4PNKmix',K.CATALYST,R.CATALYST),inp('end_nts','0.25 mM each dNTP for end repair',K.MOLECULAR,R.STRUCTURAL),inp('end_atp','1 mM ATP for the end-repair PNK component',K.MOLECULAR,R.STRUCTURAL),inp('end_conditions','Source33mMTrisacetate7/66mMpotassiumacetate/10mMMgacetate/.5mMDTT')),
       product='Selected blunt end-repaired DNA and other reaction material',
       state=blunt)
    clean('end_clean','Sourcepurification afterENDRepair; exactworkupunassembled')
    op('a_tail','Source15UKlenowexoMinus37C30min/.2mMdATP',S.TAILING,(inp('klenow','SourceKlenowexoMinus',K.CATALYST,R.CATALYST),inp('tail_nt','Source.2mMdATP',K.MOLECULAR,R.STRUCTURAL),inp('tail_conditions','Source37C30min')),
       product='Source dA-tailed DNA mixture; partial and unreacted substrates remain possible',
       state=dA_tailed_scene(
           dA_tail_only(body, top_five_prime_phosphate=True, bottom_five_prime_phosphate=True),
           'Selected dA-tailed duplex'))
    adapter_view = adapter_scene()
    adapter = inp('adapter', 'Illumina genomic DNA adapter oligo mix, 0.1 µL',
                  K.ADAPTER, R.STRUCTURAL, state=adapter_view)
    ligase = inp('ligase', 'Source 1000 U T4 DNA ligase', K.CATALYST, R.CATALYST)
    conditions = inp('ligation_conditions', 'Source room temperature for 30 minutes')
    template = x.state
    adapter_end, = adapter_view.overhangs
    insert = template.strands['top'].segs[0]
    opposite = template.strands['bottom'].segs[0]
    op('ligate', 'Ligate the Illumina adapters to the dA-tailed fragments', S.LIGATION,
       (adapter, ligase, conditions), geometry=AdapterLigationGeometry.known(
           'cohesive', template, adapter_view,
           statement='INFERRED — the vendor genomic DNA adapter forms a 12-base stem with a '
                     '3′ dT on strand B. A copy can pair with the genomic 3′ dA at each end. '
                     'The product shows the selected class with both nicks sealed at each end.',
           contact_pairs=tuple((adapter_end, end) for end in template.overhangs)),
       product='Selected fragment with a genomic DNA adapter at both ends and other reaction material',
       state=ligated_fragment(insert, opposite))
    clean('ligation_clean','SourceQIAquickPCRpurification')
    recover_gel_band('pre_pcr_gel', '2% Invitrogen E-Gel', 'the 200–400 bp region',
                     'QIAGEN MinElute Gel Extraction Kit; recovered in 12 µL')
    pcrstock=g.input('pcr_stock','Sourceprepared18cyclePCRreactionstock; exactstockquantitiesunassembled',K.MOLECULAR)
    f=g.product('pcr_forward','SourcewholeFwprimer',K.OLIGO,state=oligo(FORWARD),chemical_state=Construct([Segment('Study FW22', FORWARD)]));rev=g.product('pcr_reverse','SourcewholeRvprimer',K.OLIGO,state=oligo(REVERSE),chemical_state=Construct([Segment('Study RV23', REVERSE)]));e=g.product('pcr_enzyme','SourcePCRpolymerasecomponent; identityunassembled',K.CATALYST);nts=g.product('pcr_nts','SourcedNTPcomponentofsamePCRstock',K.MOLECULAR);buf=g.product('pcr_buffer','SourceconditioncomponentofsamePCRstock',K.CONDITION)
    g.react('pcr_components','Representcomponentsofsamepreparedstock, notfreshduplicateadditions',S.GENERIC,((pcrstock,R.TEMPLATE),),(f,rev,e,nts,buf),changes_molecule=False)
    ligated = x.state
    reverse_contact = Construct([Segment('Study RV23', REVERSE)], name='Study RV23')
    geometry = StrandPCRGeometry(
        ligated, (PCRStrandContact('top', rev.id, reverse_contact, len(REVERSE)),),
        'INFERRED — Rv pairs with the 3′ end of adapter A on the ligated strand. Fw is '
        'identical to the first 22 bases of adapter B and pairs only with the copy made '
        'from Rv, so the product ends are the two adapter termini.')
    first, = geometry.bindings()
    copy = first.product(name='First Rv copy')
    second = PrimerExtension(copy, Construct([Segment('Study FW22', FORWARD)]), len(FORWARD),
                             'Fw pairs with the adapter B complement on the first Rv copy.')
    top = [replace(part, inferred=True) for part in ligated.strands['top'].segs]
    amplified = Scene.duplex(top, label='INFERRED — adapter-flanked product of both source PCR primers')
    cycling = g.input('pcr_program', '18 cycles at 98/65/72 °C, 30 seconds per step',
                      K.CONDITION, source='Published PMC4139894 section 3.5, library preparation')
    op('pcr','Copy the adapter-ligated fragments with the printed Fw and Rv primers',S.PCR,((f,R.STRUCTURAL),(rev,R.STRUCTURAL),(e,R.CATALYST),(nts,R.STRUCTURAL),(buf,R.CONDITION),(cycling,R.CONDITION)),geometry=geometry,state=amplified,
       product='INFERRED adapter-flanked amplicons and reaction companions')
    for label, contact in (('Rv contact on the ligated strand', first),
                           ('Fw contact on the first Rv copy', second)):
        g.annotate(DetailView('pcr', 'INFERRED — ' + label, contact.statement,
                              state=contact.rows(), slot=AnnotationSlot.AFTER_WORKFLOW))
    recover_gel_band('post_pcr_gel', '2.5% agarose gel', 'the 220–500 bp region',
                     'QIAGEN gel extraction kit')
    run_source = 'Published PMC4139894 §3.5, Preparation of DNA Libraries for Sequencing'
    sequencer = g.input('genome_analyzer', 'Illumina Genome Analyzer', K.CONDITION,
                        source=run_source)
    lib = g.product('library', 'Selected SSB-seq library for cluster generation and sequencing',
                    K.LIBRARY, state=x.state)
    g.react('load', 'Submit the recovered DNA to the Genome Analyzer',
            S.GENERIC, ((x, R.TEMPLATE), (sequencer, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope(('cells', 'etoposide_condition', 'etoposide'),
                             'Published PMC4139894 §3.1, selected Methods exposure')
    g.declare_reviewed_scope(
        ('cell_wash_conditions', 'cell_wash', 'lysis_conditions', 'lyse', 'pk1_enzyme',
         'pk1_conditions', 'pk1', 'extract1_conditions', 'extract1',
         'precipitate1_conditions', 'precipitate1', 'rnase_enzyme', 'rnase_conditions',
         'rnase', 'pk2_enzyme', 'pk2_conditions', 'pk2', 'extract2_conditions',
         'extract2', 'precipitate2_conditions', 'precipitate2', 'resuspension_conditions',
         'resuspend_dna', 'qc'),
        'Published PMC4139894 §3.2, high molecular weight DNA recovery and checks',
    )
    g.declare_reviewed_scope(
        ('label_input', 'pol1', 'canonical_nts', 'dig_dutp', 'dd_nts', 'nick_conditions',
         'nick_translation', 'stop_conditions', 'stop_label', 'label_clean_conditions',
         'label_clean', 'sonication', 'sonicate', 'anti_dig_ab', 'anti_dig',
         'protein_g_beads', 'protein_g', 'capture_wash_conditions', 'capture_wash',
         'release_pk', 'release_conditions', 'release', 'capture_dna_conditions', 'capture_dna'),
        'Published PMC4139894 §3.3, selected DIG route',
    )
    g.declare_reviewed_scope(
        ('end_enzyme', 'end_nts', 'end_atp', 'end_conditions', 'end_repair', 'end_clean_conditions',
         'end_clean', 'klenow', 'tail_nt', 'tail_conditions', 'a_tail', 'adapter',
         'ligase', 'ligation_conditions', 'ligate', 'ligation_clean_conditions', 'ligation_clean',
         'pre_pcr_gel_matrix', 'pre_pcr_gel_excise', 'pre_pcr_gel_extraction', 'pre_pcr_gel',
         'pcr_stock', 'pcr_components', 'pcr_program', 'pcr', 'post_pcr_gel_matrix',
         'post_pcr_gel_excise', 'post_pcr_gel_extraction', 'post_pcr_gel',
         sequencer.id, 'load', lib.id),
        run_source,
    )
    g.sequence(lib, SequencingPlan(
        library=Construct(lib.state.strands['top'].segs, name='SSB-seq library'),
        primers=(GENOMIC_READ1,),
        acquired_roles=('Read 1',),
        read_lengths={'Read 1': 36},
        limitation='INFERRED — one 36-cycle Genome Analyzer read from the genomic DNA '
                   'sequencing primer. Methods §3.7 aligns 36 bp reads to hg19 with Bowtie 2 and removes redundant '
                   'reads. The genomic DNA kit was single-read and carried no index. DIG-labelled '
                   'patches are not base-exact break positions.'))
    g.annotate(SourceDiscrepancy(
        'pcr', 'Printed PCR primers and the Illumina genomic DNA PCR primers',
        (SourceClaim('Published PMC4139894 §3.5',
                     'Illumina primers Fw 5′-ACACTCTTTCCCTACACGACGC-3′ and Rv 5′-CAAGCAGAAGACGGCATACGAGC-3′.'),
         SourceClaim('Illumina letter of 7 September 2012, p. 10, genomic DNA PCR primers',
                     '5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT and '
                     '5′-CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT.')),
        'The model uses the printed primers. Their product ends at the two adapter termini.',
        'The printed Fw lies inside adapter B and lacks the P5 flow-cell sequence that the '
        'full Illumina PCR Primer adds; the printed Rv is the first 23 bases of the vendor primer.',
        'If the printed sequences abbreviate the vendor primers, the library also carries the full '
        'P5 end. The source does not say which oligos were ordered.'))
    g.annotate(SourceDiscrepancy(
        'etoposide', 'Etoposide exposure in Methods and the Figure 4 example',
        (SourceClaim('Published Methods §3.1', '20 µM etoposide for 20 min at 37 °C.'),
         SourceClaim('Published Figure 4 caption', '20 µM etoposide for 5 min.')),
        'Use the Methods exposure for the selected preparation.',
        'Figure 4 describes the example tracks. Its exposure is recorded separately.',
        'The source does not establish which exposure applies to every sequenced sample.'))
    g.add_source_item(SourceItem(
        'native_library_contacts', 'Historical Illumina adapter and occupied library contacts',
        'The selected Methods route models §3.5 terminal processing and amplification. '
        'The actual adapter oligo mix and occupied native PCR and sequencing contacts remain open.'))
    g.add_source_item(SourceItem(
        'acquired_read_configuration', 'Native acquisition and processed 36-base read',
        'Methods §3.7 establishes the length of aligned reads. It does not specify the '
        'native instrument cycle mask, mate structure or index acquisition.'))
    g.cover_source_item(SourceCoverage(
        'native_library_contacts', 'modelled', 'ligate',
        'Reviewed 2026-12-21: the Illumina adapter oligo mix is the standard genomic DNA '
        'adapter, drawn as inferred from the 2012 Illumina letter (vendor rule 2026-12-20). '
        'Rv and Fw contacts are computed on the ligated strand and first copy.'))
    g.cover_source_item(SourceCoverage(
        'acquired_read_configuration', 'modelled', 'library',
        'Reviewed 2026-12-21: the genomic DNA kit is single-read without an index; one '
        '36-cycle read from the genomic DNA sequencing primer is drawn as inferred.'))
    return g

PAGE_FILE = 'ssb-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import render_annotations
    from seqprimers import diagram, read_spec, read_spec_table

    graph = protocol_graph()
    graph.require_publishable()
    title = 'SSB-seq library preparation'
    enriched = graph.materials['capture_dna_kept']
    workflow = Workflow(MolecularState('HCT116 genomic DNA recovered after anti-DIG capture',
                                       tuple(enriched.state.rows())), track_graph=False)
    for material, action, note in (
        ('end_repair_product', 'Polish the recovered DNA to a blunt duplex',
         'Both 5′ ends carry a phosphate after end repair.'),
        ('a_tail_product', 'Add a 3′ dA to each end of the repaired fragment',
         'The two 3′ dA tails are on opposite strands.'),
        ('ligate_product', 'Ligate genomic DNA adapters to the dA-tailed fragment',
         'INFERRED — the 3′ dT of adapter B pairs with each genomic 3′ dA; adapter A '
         'supplies the 5′ phosphate at the other nick.'),
        ('pcr_product', 'Copy the adapter-ligated fragments with the printed Fw and Rv primers',
         'INFERRED — Rv primes on adapter A; Fw primes on the adapter B complement of the first copy.'),
        ('library', 'Recover the 220–500 bp region for sequencing',
         'The selected amplicons keep both adapter termini.'),
    ):
        workflow.react(action, graph.materials[material].state.rows(), name=action, note=note)
    library = graph.materials['library']
    return "\n".join((
        head(title),
        '<main class="wrap" data-protocol-complete="true"><h1>' + title + '</h1>',
        '<p><a href="01_ssb-seq.html">Research notes</a></p>',
        info('The workflow starts with the anti-DIG-enriched human DNA. INFERRED — the adapter is '
             'the standard Illumina genomic DNA adapter of the period. The study names only an '
             '“Adaptor oligo mix”. <a href="#sequencing-readout">Sequencing readout</a>'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>Library preparation</h2>',
        workflow_panel(workflow),
        '<details><summary>Full preparation from cells to the sequenced library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>PCR primer contacts on the ligated fragment and the first copy</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        diagram(Construct(library.state.strands['top'].segs), (GENOMIC_READ1,),
                caption='INFERRED — SSB-seq library and the genomic DNA Read 1 site'),
        read_spec_table((
            read_spec('Read 1', 36,
                      'Genomic sequence next to adapter B, aligned to hg19 to measure '
                      'DIG-enriched fragment coverage.', 'include'),
        ), 'The source used an Illumina Genome Analyzer and reports 36-base aligned reads. '
           'One 36-cycle read is inferred. The library has no index. Coverage reports '
           'nick-associated enrichment; the nick coordinate remains unresolved.'),
        '</section>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('SourceDIGbeforephysicalshear',g.steps['sonicate'].inputs[0].material,'label_clean_kept');c('AntiDIGbindsbeforeProteinG',g.steps['protein_g'].inputs[0].material,'anti_dig_product');c('AffinitywashprecedescaptureDNArelease',g.steps['release'].inputs[0].material,'capture_wash_kept');c('PCRusesactualgelband',g.steps['pcr'].inputs[0].material,'pre_pcr_gel_kept');c('Source500ugselectedafterQC',g.steps['label_input'].inputs[0].material,'qc_production');c('WholeRvsource23nt',len(REVERSE),23)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'ijms150713111_PMC4139894.xml.txt'
    if have(c,Source(p,'https://doi.org/10.3390/ijms150713111')):
        t=''.join(p.read_text().split());c('PublishedwholeFwsource',FORWARD in t,True);c('PublishedwholeRvsource',REVERSE in t,True);c('SourceDIG/terminatorinventory','digoxigenin-11-dUTP' in t and 'ddATP' in t and '1000units' in t,True)
    candidate, rv, fw = historical_adapter_reference()
    c('Candidate genomic DNA adapter has a 12-base paired stem',
      len(candidate.strands['arm A'].segs[0]), 12)
    c('Candidate RV footprint is on the terminal part of genomic DNA arm A',
      rv.template.top()[slice(*rv.site())], revcomp(REVERSE))
    c('Candidate FW footprint is present on the first extended copy',
      fw.template.top()[slice(*fw.site())], revcomp(FORWARD))
    c('Adapter dT contacts both genomic dA tails',
      g.steps['ligate'].geometry.cohesive_end_compatibility(), True)
    c('Library spans adapter B to adapter A',
      (g.materials['library'].state.strands['top'].segs[0].top, g.materials['library'].state.strands['top'].segs[-1].top),
      (GENOME_ANALYZER_B[:-13], GENOME_ANALYZER_A[12:]))
    c('Publishable graph', g.publication_problems(), []);c.report()
if __name__=='__main__':selftest()
