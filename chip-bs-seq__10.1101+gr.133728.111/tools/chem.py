"""Source-owned ChIP-BS-seq operational graph; unresolved molecular geometry is explicit."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Construct, Scene, Segment, workflow_from_protocol_graph, workflow_panel
from endprep import blunt_duplex_scene, dA_tailed_scene, repair_and_dA_tail
from illumina import STEM, TRUSEQ_READ1
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SequencingPlan, SourceItem, Terminal, Disposition
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from page import head, info
from seqprimers import read_spec, read_spec_table

PAGE_FILE = 'chip-bs-seq.html'
SOURCE = 'Brinkman et al.2012 DOI10.1101/gr.133728.111; published PMC3371717 Methods140–150 and Fig1A.'
READOUT = (
    'Read 1 measures bisulfite-derived genomic DNA enriched for H3K27me3. '
    'The Methods describe a standard 36-base acquisition on Genome Analyzer IIx '
    'or HiSeq 2000, with low and high size-fraction reads combined after sequencing. '
    'The matched HCT116 H3K27me3 ChIP-BS deposit GSM699327 (SRR363943) is '
    'single-end on Genome Analyzer IIx. Its 79,361,626 deposited reads are fixed at '
    '35 bases. The archive groups them under one accession and leaves fraction assignments open.'
)
ADAPTER_REFERENCE = (
    'Illumina Genomic DNA oligo listing, doc. 1000000002694 v22, Adapters, '
    'and Smith et al. (2009), End Repair and Adapter Ligation of DNA Fragments'
)


def protocol_graph():
    g = ProtocolGraph('ChIP-BS-seq — captured DNA to bisulfite library', authority=SOURCE, representation='published_instance')
    def operation(key, label, kind, material, reagent_label, output_label=None, additional=(), molecular_reagent=False, state=None, **kw):
        enzyme = kind in {S.END_REPAIR, S.TAILING}
        reagent = g.input(key + '_reagent', reagent_label, K.CATALYST if enzyme else (K.MOLECULAR if molecular_reagent else K.CONDITION))
        product = g.product(key + '_material', output_label or label + '; retained mixture and carryover unquantified', K.MOLECULAR, state=state)
        g.react(key, label, kind, ((material, R.TEMPLATE), (reagent, R.CATALYST if enzyme else (R.STRUCTURAL if molecular_reagent else R.CONDITION)))+tuple(additional), (product,), **kw)
        return product
    def recover(key, material, label, *, molecular_reagent=False, retained_label=None, source=None):
        reagent = g.input(key + '_procedure', label, K.MOLECULAR if molecular_reagent else K.SELECTION, source=source)
        retained = g.product(key, retained_label or 'Physically recovered source preparation; exact recovery and purity unassigned',
                             K.MOLECULAR, state=material.state)
        waste = g.product(key + '_waste', 'Source-separated fractions; exact molecular composition unassigned', K.WASTE)
        g.react(key + '_step', label, S.CLEANUP, ((material, R.TEMPLATE), (reagent, R.STRUCTURAL if molecular_reagent else R.SELECTION)), (retained, waste), source=source)
        g.discard(waste, 'Source physical separation; no ideal depletion or recovery claim.')
        return retained
    chip_source = ('Brinkman 2012, Methods line 140, delegates chromatin harvesting and ChIP; '
                   'Denissov 2007, ChIP and ChIP cloning, p. 952, primary IP route.')
    source_cells = g.input('source_cells', 'HCT116 source cells', K.BIOLOGICAL,
                           primary=True, source=SOURCE)
    fixed = operation('fix_chromatin', 'Fix chromatin before harvesting', S.CROSS_LINKING,
                      source_cells, 'Formaldehyde fixation from the delegated method',
                      output_label='Fixed HCT116 chromatin in the retained cell material',
                      source=chip_source)
    quenched = operation('quench_fixation', 'Quench residual fixative', S.QUENCHING,
                         fixed, 'Glycine from the delegated method', source=chip_source)
    sheared = operation('shear_chromatin', 'Shear fixed chromatin before immunocapture',
                        S.FRAGMENTATION, quenched, 'Cell wash and resuspension, then sonication',
                        output_label='Sheared chromatin with soluble and insoluble material',
                        source=chip_source)
    chromatin = recover('chromatin', sheared, 'Clarify the sheared chromatin by centrifugation',
                         retained_label='INFERRED — clarified soluble chromatin for H3K27me3 capture',
                         source=chip_source)
    g.declare_reviewed_scope(('source_cells', 'fix_chromatin_reagent', 'fix_chromatin',
                              'quench_fixation_reagent', 'quench_fixation',
                              'shear_chromatin_reagent', 'shear_chromatin',
                              'chromatin_procedure', 'chromatin_step'), chip_source)
    antibody = g.input('chip_reagent', 'Anti-H3K27me3 (Millipore 07-449)', K.SELECTION)
    captured = g.product('chip_bound', 'Capture fraction containing H3K27me3-associated chromatin',
                         K.MOLECULAR)
    unbound = g.product('chip_unbound', 'Nonretained ChIP fraction', K.MOLECULAR)
    g.react('chip', 'Immunoprecipitate H3K27me3-associated chromatin', S.AFFINITY_CAPTURE,
            ((chromatin, R.TEMPLATE), (antibody, R.SELECTION)), (captured, unbound))
    g.mark_terminal(Terminal(unbound.id, Disposition.UNRESOLVED,
                             'The fate of nonretained chromatin is unassigned.'))
    eluted = recover('chip_elution', captured, 'Elute the captured chromatin from the affinity support',
                     retained_label='Released chromatin before cross-link reversal', source=chip_source)
    reversed_links = operation('chip_release', 'Reverse cross-links in the recovered eluate',
                               S.THERMAL_TREATMENT, eluted,
                               'Heat and salt reaction described by the cited ChIP procedure',
                               output_label='Released DNA-containing mixture before extraction', source=chip_source)
    dna = recover('chip_material', reversed_links, 'Recover DNA by extraction and precipitation', source=chip_source)
    g.declare_reviewed_scope(('chip_elution_procedure', 'chip_elution_step', 'chip_release_reagent',
                              'chip_release', 'chip_material_procedure', 'chip_material_step'), chip_source)
    selected = g.product('chip_100ng','Actual100ng captured ChIP DNA allocated for source library preparation',K.MOLECULAR)
    unused = g.product('chip_stock','Untransferred captured DNA if any; amount/lateruse unassigned',K.MOLECULAR)
    g.react('chip_allocation','Source100ng capturedDNA input allocation',S.SPLIT,((dna,R.TEMPLATE),),(selected,unused))
    g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'No positive remaining DNA amount inferred.'))
    dna=selected
    def atp_buffer(key):
        stock=g.input(key+'_stock','Actual1xT4LigaseBuffer-with-ATP working contribution',K.MOLECULAR)
        buffer=g.product(key+'_buffer','Buffer component of same actual source working reagent',K.CONDITION)
        atp=g.product(key+'_atp','ATP co-present in same actual buffer; dose unassigned',K.MOLECULAR)
        g.react(key+'_components','Expose co-present ATP/buffer, not fresh extra ATP',S.GENERIC,((stock,R.STRUCTURAL),),(buffer,atp),changes_molecule=False)
        return ((buffer,R.CONDITION),(atp,R.STRUCTURAL))
    repair_nt=g.input('repair_nt','Actual0.125mMeach dATP,dCTP,dGTP,dTTP contribution; stock packaging unassigned',K.MOLECULAR)
    repair_buffer=atp_buffer('repair_buffer')
    insert = Segment('ChIP DNA fragment', 'XXX...XXX', placeholder=True)
    genomic_duplex = Construct((insert,))
    repaired = blunt_duplex_scene(
        genomic_duplex, five_prime_phosphates=(True, True),
        label='Representative end-repaired ChIP DNA')
    dna = operation('repair', 'Source T4 DNA polymerase, Klenow and PNK end repair', S.END_REPAIR, dna, 'Actual6UT4DNApolymerase/2.5UKlenow/20UPNK catalyst contributions; stockcount unassigned',additional=((repair_nt,R.STRUCTURAL),)+repair_buffer, state=repaired)
    dna = recover('repair_extract', dna, 'Recover aqueous DNA after phenol/chloroform/isoamyl alcohol extraction',
                  molecular_reagent=True)
    dna = recover('repair_cleanup', dna, 'Recover end-repaired DNA by ethanol precipitation', molecular_reagent=True)
    tail_nt=g.input('tail_datp','Actual0.5mM dATP molecular contribution',K.MOLECULAR)
    tail_buffer=g.input('tail_buffer','Actual1xNEBBuffer2',K.CONDITION)
    tailed = dA_tailed_scene(repair_and_dA_tail(genomic_duplex),
                             label='Representative dA-tailed ChIP DNA')
    dna = operation('a_tail', 'Source exo-minus Klenow adenylation', S.TAILING, dna, 'Actual10UKlenowexo-minus catalyst',additional=((tail_nt,R.STRUCTURAL),(tail_buffer,R.CONDITION)), state=tailed)
    dna = recover('tail_extract', dna, 'Recover aqueous DNA after phenol extraction', molecular_reagent=True)
    dna = recover('tail_cleanup', dna, 'Recover dA-tailed DNA by ethanol precipitation', molecular_reagent=True)
    adapter_stem = Segment('Genomic adapter stem interval', STEM, inferred=True)
    adapter_bottom = Segment('Opposite stem interval', TRUSEQ_READ1[-len(STEM)-1:-1],
                             inferred=True)
    adapter_view = Scene()
    adapter_view.strand('stem donor', (adapter_stem,),
                        label='INFERRED — legacy genomic adapter stem, C supplied as 5mC')
    adapter_view.anneal(
        'methylated adapter end', (adapter_bottom, Segment('terminal dT', 'T', inferred=True)),
        to='stem donor', pair=(adapter_bottom.name, adapter_stem.name),
        label='Reciprocal adapter stem and 3′ dT, C supplied as 5mC',
    )
    adapter_end = adapter_view.ligation_end('methylated adapter end', 'terminal dT', kind='cohesive',
                              polarity='3-prime', owner='adapter',
                              text='Inferred dT overhang complementary to the source dA tail')
    adapter = g.input(
        'methylated_adapter',
        'Preannealed ATDBio Illumina genomic adapters, with 5mC at adapter cytosines',
        K.ADAPTER, state=adapter_view, inferred=True,
        source=SOURCE + ' Adapter model from ' + ADAPTER_REFERENCE,
    )
    ligation_buffer=atp_buffer('ligation_buffer')
    ligase = g.input('ligase', 'Actual2000UT4DNA ligase;16°C16–20h', K.CATALYST)
    retained_insert, paired_tail = dna.state.strands['top'].segs
    shown_tail, = (end for end in dna.state.overhangs if end.strand == 'top')
    local_seal = Scene.duplex(
        (retained_insert, paired_tail, adapter_stem),
        label='INFERRED — one sealed dA/dT junction with the legacy stem interval',
    )
    local_seal.note('top', 'Adapter-stem C positions represent supplied 5mC.')
    local_seal.note('bottom', 'Adapter-stem C positions represent supplied 5mC.')
    local_seal.junction('top', paired_tail.name, adapter_stem.name, 'Genomic 3′ dA to adapter 5′ end')
    local_seal.junction('bottom', retained_insert.name + "'", paired_tail.name + "'",
                        'Adapter 3′ dT to genomic 5′ end')
    ligated = g.product(
        'ligated', 'Adapter-ligated DNA plus free methylated adapters, ligase and possible unligated DNA',
        K.MOLECULAR, state=local_seal, inferred=True,
    )
    boundary = AdapterLigationGeometry.known(
        'cohesive', dna.state, adapter.state, contact_pairs=((adapter_end, shown_tail),),
        statement=('Brinkman et al. use a dA-tailed substrate and preannealed methylated Illumina '
                   'genomic adapters. Smith et al. (2009), End Repair and Adapter Ligation of DNA '
                   'Fragments, describes the corresponding adapter 3′ dT overhang and protection '
                   'of adapter cytosines by methylation. The historical vendor family supports '
                   'the inferred stem. The ATDBio fork arms and full orders remain open.'))
    g.react('ligate', 'INFERRED dA/dT contact — ligate methylated adapters before bisulfite treatment', S.LIGATION, ((dna, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST))+ligation_buffer, (ligated,), geometry=boundary)
    dna = recover('ligation_extract', ligated, 'Recover aqueous DNA after phenol extraction', molecular_reagent=True)
    dna = recover('ligation_cleanup', dna, 'Recover ligated DNA by ethanol precipitation', molecular_reagent=True)
    carrier = g.input('carrier', 'Source50ng sheared/dephosphorylated E.coli K12 DNA carrier; no assumed adapter or experimental barcode', K.MOLECULAR)
    before_conversion = deepcopy(dna.state)
    before_conversion.strand('carrier', (role('Separate sheared carrier DNA'),))
    mixed = g.product('carrier_mix', 'Adapter-ligated ChIP DNA and physically distinct carrier DNA',
                      K.MOLECULAR, state=before_conversion)
    g.react('add_carrier', 'Add source carrier for gel isolation and bisulfite conversion',
            S.GENERIC, ((dna, R.TEMPLATE), (carrier, R.SPIKE_IN)), (mixed,), changes_molecule=False)
    after_conversion = Scene()
    after_conversion.strand(
        'retained converted strand',
        (role('Converted genomic interval'), paired_tail, adapter_stem),
        label='INFERRED — surviving strand across the original dA-to-adapter seal',
    )
    after_conversion.junction('retained converted strand', paired_tail.name, adapter_stem.name,
                              'Retained ligation boundary in this surviving strand')
    after_conversion.note('retained converted strand', 'Supplied adapter 5mC is protected in this model.')
    opposite_adapter, opposite_tail, _ = local_seal.strands['bottom'].segs
    opposite_tail = replace(opposite_tail, name='Adapter terminal dT retained at the seal')
    opposite_strand = 'reciprocal converted strand'
    opposite_genome = role('Converted genomic interval on the reciprocal strand')
    after_conversion.strand(
        opposite_strand, (opposite_adapter, opposite_tail, opposite_genome),
        label='INFERRED — reciprocal surviving strand across the adapter-to-genomic seal',
    )
    after_conversion.junction(opposite_strand, opposite_tail.name, opposite_genome.name,
                              'Retained reciprocal ligation boundary')
    after_conversion.note(opposite_strand, 'Supplied adapter 5mC is protected in this model.')
    after_conversion.strand('carrier and degradation products',
                            (role('Possible carrier DNA and conversion degradation products'),))
    low = g.product('low', 'Excised low-size gel slice containing DNA and possible carrier', K.MOLECULAR, state=before_conversion)
    high = g.product('high', 'Excised high-size gel slice containing DNA and possible carrier', K.MOLECULAR, state=before_conversion)
    rejected = g.product('gel_reject', 'Physically excluded gel fractions; composition unassigned', K.WASTE)
    gel = g.input('gel', '2.5% NuSieve agarose; separate apparent 200–400 bp and 400–550 bp windows', K.SELECTION)
    ladder = g.input('gel_ladder', 'Independent 50 bp DNA marker lane', K.MOLECULAR)
    stain = g.input('marker_stain', 'SYBR Green for the marker lane', K.CONDITION)
    band_guide = g.product('marker_windows', 'Marker-derived boundaries marked on the gel', K.CONDITION)
    g.react('mark_size_windows', 'Use the stained marker lane to mark both excision windows',
            S.GENERIC, ((ladder, R.TEMPLATE), (stain, R.CONDITION)), (band_guide,),
            changes_molecule=False, source=SOURCE)
    g.react('size_split', 'Excise separate low and high gel slices', S.SELECTION,
            ((mixed, R.TEMPLATE), (gel, R.SELECTION), (band_guide, R.CONDITION)),
            (low, high, rejected))
    g.discard(rejected, 'Actual unexcised gel fractions; migration ranges are not exact final molecular lengths.')
    for branch, sample in (('low', low), ('high', high)):
        sample = recover(branch + '_gel_extract', sample, 'Recover DNA from this slice using MinElute Gel Extraction')
        # Diagnostic PCR consumes an aliquot; it is never the preparative bisulfite input.
        def diagnostic(key, material, stage):
            main=g.product(key+'_retained','Retained source preparation after analytical consumption; actual volume unassigned',K.MOLECULAR,state=material.state)
            aliquot=g.product(key+'_aliquot','Actual three0.3ul template aliquots for source diagnostic cycle-comparison reactions',K.MOLECULAR,state=material.state)
            g.react(key,'Allocate actual diagnosticPCR material before separate retained preparation'+stage,S.SPLIT,((material,R.TEMPLATE),),(main,aliquot))
            supplies=g.input(key+'_supplies','Actual three10ul diagnosticPCR reagent inventories; packaging/stockcount unassigned',K.MOLECULAR)
            f=g.product(key+'_f','LPX1.1 diagnostic primer0.3uM; body unreviewed',K.OLIGO)
            r=g.product(key+'_r','LPX2.1 diagnostic primer0.3uM; body unreviewed',K.OLIGO)
            cat=g.product(key+'_cat','Actual0.5UPfuTurboCx per diagnostic10ul reaction',K.CATALYST)
            nt=g.product(key+'_nt','Actual0.25mMeach diagnostic dNTP contribution',K.MOLECULAR)
            buffer=g.product(key+'_buffer','Actual1xTurboCx buffer contribution',K.CONDITION)
            g.react(key+'_components','Expose actual diagnostic supply classes; not a documented premix',S.GENERIC,((supplies,R.STRUCTURAL),),(f,r,cat,nt,buffer),changes_molecule=False)
            qc=g.product(key+'_qc','Diagnostic PCR products for analytical gel',K.MOLECULAR)
            g.react(key+'_amplify','Source three independent diagnostic10ul reactions; cycle comparison'+('15/19/22' if 'after' in stage else '10/15/20'),S.PCR,((aliquot,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(cat,R.CATALYST),(nt,R.STRUCTURAL),(buffer,R.CONDITION)),(qc,),geometry=PCRGeometry.unavailable(aliquot.state,reason='The diagnostic PCR uses an analytical aliquot of the '+('converted stock' if 'after' in stage else 'unconverted stock')+'. The LPX orders and local contacts on that aliquot remain open.'))
            gel = g.input(key + '_gel', 'Analytical gel for comparing diagnostic PCR cycle counts',
                          K.CONDITION)
            assay = g.product(key + '_gel_assay', 'Diagnostic PCR material analyzed on the gel', K.QC)
            decision = None
            products = (assay,)
            if 'after' in stage:
                decision = g.product(key + '_cycle_choice', 'Lowest cycle count yielding visible product in the desired size range',
                                     K.CONDITION)
                products += (decision,)
            g.react(key + '_run_gel', 'Compare diagnostic PCR products on an analytical gel',
                    S.GENERIC, ((qc, R.TEMPLATE), (gel, R.CONDITION)), products,
                    changes_molecule=False, source='Published ChIP-BS Methods lines 148 and 150')
            g.mark_terminal(Terminal(assay.id, Disposition.QC,
                'Analytical PCR products stay outside the preparative amplification.'))
            return main, decision
        sample, _ = diagnostic(branch + '_pre_qc', sample, ' before bisulfite')
        for suffix, order in (('_bisulfite', 'First'), ('_bisulfite_repeat', 'Second')):
            sample = operation(
                branch + suffix, order + ' EpiTect bisulfite treatment', S.CHEMICAL_CONVERSION,
                sample, 'Source EpiTect FFPE treatment mix',
                output_label='Bisulfite-treated DNA with unresolved conversion and degradation classes',
                state=after_conversion,
            )
        # Brinkman names the FFPE procedure but leaves the kit edition and the
        # handoff between the two treatments unspecified. Apply the period
        # handbook only to the recovery of the twice-treated DNA.
        bound = recover(
            branch + '_epitect_bind', sample,
            'INFERRED — Bind treated DNA to the EpiTect spin column and wash',
            retained_label='Treated DNA retained on the washed column membrane',
        )
        desulfonated = operation(
            branch + '_epitect_desulfonate', 'INFERRED — Desulfonate membrane-bound DNA',
            S.CHEMICAL_CONVERSION, bound, 'EpiTect desulfonation buffer (BD)',
            output_label='Membrane-bound DNA after desulfonation; conversion occupancy unassigned',
            state=after_conversion,
        )
        washed = recover(
            branch + '_epitect_desalt', desulfonated,
            'INFERRED — wash retained DNA with EpiTect Buffer BW after desulfonation',
            retained_label='Desulfonated DNA retained on the washed column')
        sample = recover(branch + '_epitect_elute', washed,
                         'INFERRED — elute the twice-treated DNA with EpiTect Buffer EB')
        sample, cycles = diagnostic(branch + '_post_qc', sample, ' after bisulfite')
        pcr_input = g.product(branch + '_pcr_input', 'Representative 3 µL preparative PCR aliquot',
                              K.MOLECULAR, state=sample.state)
        peer_templates = g.product(branch + '_pcr_peer_templates', 'Seven separately allocated 3 µL PCR aliquots',
                                   K.MOLECULAR, state=sample.state)
        backup = g.product(branch + '_backup', 'Source untransferred bisulfite DNA after diagnostic consumption and24ul preparative allocation; remaining volume unassigned, stored−80C', K.MOLECULAR)
        g.react(branch + '_pcr_split', 'Retain backup separately from preparative PCR aliquots', S.SPLIT, ((sample, R.TEMPLATE),), (pcr_input, peer_templates, backup))
        g.mark_terminal(Terminal(backup.id, Disposition.STORED, 'Source backup stored at−80°C; not chemically destroyed or added to the library.'))
        pcr_source = 'Published PMC3371717 Methods, ChIP-BS post-bisulfite amplification, line 150'
        f = g.input(branch + '_lpx1', 'Illumina LPX1.1 at 0.3 µM per preparative reaction',
                    K.OLIGO, source=pcr_source)
        r = g.input(branch + '_lpx2', 'Illumina LPX2.1 at 0.3 µM per preparative reaction',
                    K.OLIGO, source=pcr_source)
        nts=g.input(branch+'_pcr_nt','Actual0.25mMeachdNTP for each25ul preparativePCR; stockcount unassigned',K.MOLECULAR)
        buffer=g.input(branch+'_pcr_buffer','Actual1xTurboCx buffer for preparativePCR',K.CONDITION)
        enzyme = g.input(branch + '_polymerase', 'Source1.25UPfuTurboCx Hotstart per25ul preparative reaction; cycle count chosen from analytical gels, not universally22', K.CATALYST)
        pcr_products = []
        retained = pcr_input.state.strands['retained converted strand']
        amplified_region = Scene.duplex(
            list(retained.segs[1:]),
            label='INFERRED — internal copied dA-to-adapter interval of a preparative amplicon',
        )
        amplified_region.note('top', 'The copy preserves the adapter base identities at the '
                              'internal seal. LPX-derived ends remain open.')
        amplified_region.junction('top', paired_tail.name, adapter_stem.name,
                                  'Copied position of the original dA-to-adapter seal')
        amplified_region.strand(
            'residual material', (role('Possible converted template, carrier and primer material'),),
        )
        extra_inputs = ((f, R.STRUCTURAL), (r, R.STRUCTURAL), (enzyme, R.CATALYST),
                        (nts, R.STRUCTURAL), (buffer, R.CONDITION), (cycles, R.CONDITION))
        for suffix, template, label in (
            ('', pcr_input, 'Amplify the representative preparative aliquot'),
            ('_peers', peer_templates, 'Amplify the seven remaining aliquots separately'),
        ):
            output = g.product(branch + '_amplified' + suffix, label + '; copies and residual material',
                               K.MOLECULAR, state=amplified_region)
            pcr_products.append(output)
            g.react(branch + '_amplify' + suffix, label, S.PCR,
                    ((template, R.TEMPLATE), *extra_inputs), (output,),
                    source=pcr_source, geometry=PCRGeometry.unavailable(
                        template.state, reason='LPX1.1 and LPX2.1 also amplify the retained preparative aliquots. Their original '
                                               'ordered bases and occupied sites on the converted methyl-adapter strands '
                                               'remain unresolved. The diagnostic gel supplies cycle selection.'))
        product = g.product(branch + '_pcr', 'Eight preparations entering the MinElute workup',
                            K.MOLECULAR, state=amplified_region)
        g.react(branch + '_collect_pcrs', 'Track the completed preparations for purification',
                S.GENERIC, tuple((result, R.TEMPLATE) for result in pcr_products), (product,),
                changes_molecule=False, source=pcr_source)
        g.declare_reviewed_scope((branch + '_amplify_peers', branch + '_collect_pcrs'), pcr_source)
        minelute = 'QIAGEN MinElute Handbook 03/2008, PCR Purification Kit spin protocol, pp. 18–19'
        bound_pcr = recover(branch + '_column_bound', product,
                            'INFERRED — load the PCR product with PB and retain DNA on MinElute',
                            retained_label='PCR-derived DNA retained on the MinElute membrane',
                            source=minelute)
        product = recover(branch + '_column', bound_pcr,
                          'INFERRED — wash the retained DNA with PE and collect the eluate',
                          retained_label='MinElute-purified PCR library for final gel selection',
                          source=minelute)
        g.declare_reviewed_scope((
            branch + '_column_bound_procedure', branch + '_column_bound_step',
            branch + '_column_procedure', branch + '_column_step',
        ), minelute)
        gel_source = 'Published PMC3371717 Methods, lines 146 and 150'
        window = '140–340 bp' if branch == 'low' else '340–490 bp'
        matrix = g.input(branch + '_final_gel_matrix', 'SYBR Green-stained final gel',
                         K.SELECTION, source=gel_source)
        band = g.product(branch + '_final_band', f'Excised amplified DNA near the reported {window} region',
                         K.MOLECULAR, state=product.state)
        excluded = g.product(branch + '_final_off_band', 'Remaining final gel',
                             K.WASTE)
        g.react(branch + '_final_band_select', f'INFERRED — select the PCR product near the reported {window} region',
                S.SELECTION, ((product, R.TEMPLATE), (matrix, R.SELECTION)), (band, excluded),
                source=gel_source, changes_molecule=False)
        g.discard(excluded, 'Gel material outside the selected amplified-DNA region.')
        product = recover(branch + '_final_gel', band,
                          'Recover amplified DNA from the excised gel without adding carrier',
                          source=gel_source)
        g.declare_reviewed_scope((matrix.id, branch + '_final_band_select',
                                  branch + '_final_gel_procedure', branch + '_final_gel_step'),
                                 gel_source)
        lib = g.product(branch + '_library', 'Source'+branch+' library after gel/qc/Quant-iT; exact duplex/end geometry unassembled', K.LIBRARY, state=product.state)
        gel_qa=g.product(branch+'_final_gel_qa','Source final analytical-gel material; amount unassigned',K.QC, state=product.state)
        quant_qa=g.product(branch+'_quant_qa','Source Quant-iT dsDNA analytical material; amount unassigned',K.QC, state=product.state)
        g.react(branch+'_assessment','Separate actual final-gel/Quant-iT allocations from retained production library',S.SPLIT,((product,R.TEMPLATE),),(gel_qa,quant_qa,lib))
        g.declare_reviewed_scope((branch+'_assessment',), gel_source)
        for key, aliquot, assay in (
            ('gel_qc', gel_qa, '4%–20% TBE Criterion precast analytical gel'),
            ('quant_qc', quant_qa, 'Quant-iT dsDNA HS assay'),
        ):
            assay_input = g.input(f'{branch}_{key}_assay', assay, K.CONDITION, source=gel_source)
            result = g.product(f'{branch}_{key}_result', f'Final library QC result from {assay}', K.QC)
            g.react(f'{branch}_{key}', f'Assess the separate library aliquot with {assay}', S.GENERIC,
                    ((aliquot, R.TEMPLATE), (assay_input, R.CONDITION)), (result,),
                    changes_molecule=False, source=gel_source)
            g.mark_terminal(Terminal(result.id, Disposition.QC, 'Separate analytical result.'))
        g.declare_reviewed_scope(tuple(f'{branch}_{key}{suffix}'
                                       for key in ('gel_qc', 'quant_qc')
                                       for suffix in ('', '_assay')), gel_source)
        run_source = 'Published PMC3371717 Methods, JATS 150'
        instrument = g.input(branch+'_instrument', 'Genome Analyzer IIx or HiSeq 2000',
                             K.CONDITION, source=run_source)
        submitted = g.product(branch+'_submitted', f'{branch.title()} size fraction submitted for sequencing',
                              K.LIBRARY, state=lib.state, source=run_source)
        g.react(branch+'_submit', f'Submit the retained {branch} size fraction for acquisition',
                S.GENERIC, ((lib, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
                changes_molecule=False, source=run_source)
        g.declare_reviewed_scope((instrument.id, branch+'_submit', submitted.id), run_source)
        g.sequence(submitted, SequencingPlan(
            acquired_roles=('Read 1',),
            read_lengths={'Read 1': 36},
            read_uses={'Read 1': 'Map the bisulfite-derived read and infer cytosine methylation from the aligned base.'},
            limitation=READOUT + ' Occupied sequencing-primer sites and index acquisition remain open.'))
    g.declare_reviewed_scope(('gel','gel_ladder','marker_stain','mark_size_windows','marker_windows','size_split','low_gel_extract_procedure','low_gel_extract_step',
                              'high_gel_extract_procedure','high_gel_extract_step'),
                             'Published PMC3371717 Methods, gel selection and analytical PCR, JATS lines 146–148')
    g.declare_reviewed_scope(
        tuple(branch + suffix for branch in ('low', 'high') for suffix in (
            '_epitect_bind_procedure', '_epitect_bind_step', '_epitect_desulfonate_reagent',
            '_epitect_desulfonate', '_epitect_desalt_procedure', '_epitect_desalt_step',
            '_epitect_elute_procedure', '_epitect_elute_step')),
        'Brinkman Methods150 delegates FFPE conversion; QIAGEN EpiTect Bisulfite Handbook '
        '09/2009, pp.28–30, FFPE steps 6–18. Exact study handbook edition unassigned.',
    )
    g.declare_reviewed_scope(
        ('chromatin', 'chip_reagent', 'chip'),
        'Published PMC3371717 Methods line 140, H3K27me3 antibody assignment and delegated ChIP workup.')
    g.declare_reviewed_scope(
        ('chip_allocation', 'repair_nt', 'repair_buffer_stock', 'repair_buffer_components',
         'repair_reagent', 'repair', 'repair_extract_procedure', 'repair_extract_step',
         'repair_cleanup_procedure', 'repair_cleanup_step'),
        'Published PMC3371717 Methods line 144, ChIP DNA input, end repair and solvent/ethanol recovery.')
    g.declare_reviewed_scope(
        ('tail_datp', 'tail_buffer', 'a_tail_reagent', 'a_tail', 'tail_extract_procedure',
         'tail_extract_step', 'tail_cleanup_procedure', 'tail_cleanup_step',
         'methylated_adapter', 'ligation_buffer_stock', 'ligation_buffer_components',
         'ligase', 'ligate', 'ligation_extract_procedure', 'ligation_extract_step',
         'ligation_cleanup_procedure', 'ligation_cleanup_step', 'carrier', 'add_carrier'),
        'Published PMC3371717 Methods lines 144–146, dA tailing, methylated adapter stock, '
        'ligation workup and carrier addition; exact methylated adapter orders remain open.')
    for branch in ('low', 'high'):
        g.declare_reviewed_scope(
            tuple(branch + suffix for suffix in (
                '_pre_qc', '_pre_qc_supplies', '_pre_qc_components', '_pre_qc_amplify',
                '_pre_qc_gel', '_pre_qc_run_gel')),
            'Published PMC3371717 Methods line 148, pre-conversion diagnostic PCRs and their gel.')
        g.declare_reviewed_scope(
            tuple(branch + suffix for suffix in (
                '_bisulfite', '_bisulfite_reagent', '_bisulfite_repeat', '_bisulfite_repeat_reagent',
                '_post_qc', '_post_qc_supplies', '_post_qc_components', '_post_qc_amplify',
                '_post_qc_gel', '_post_qc_run_gel', '_pcr_split', '_lpx1', '_lpx2', '_pcr_nt',
                '_pcr_buffer', '_polymerase', '_pcr_input', '_pcr_peer_templates',
                '_amplify')),
            'Published PMC3371717 Methods line 150, repeated FFPE treatment, diagnostic cycle '
            'selection, preparative amplification and stored remainder; exact LPX orders remain open.')
    g.add_source_item(SourceItem('predecessors', 'Remaining directly cited originals and historical kit geometry',
                                 'The scoped Gu 2010 comparator confirms distinct cycle-selection and '
                                 'production PCR. Local ChIP-BS conditions and stock assignments control. '
                                 'Brinkman Methods lines 144–150 assigns dA tailing, ATDBio methylated '
                                 'adapters and Illumina LPX 1.1/2.1 to this library. Smith 2009, '
                                 'End Repair and Adapter Ligation of DNA Fragments and Size Selection, '
                                 'supports the dA/dT contact and names the same PCR primers. '
                                 'The legacy Illumina Genomic DNA stem is inferred. Exact ATDBio '
                                 'arms, LPX orders and occupied contacts remain open.'))
    return g


def render_page():
    g = protocol_graph()
    return '\n'.join((
        head('ChIP-BS-seq'), '<main class="wrap"><h1>ChIP-BS-seq</h1>',
        '<p><a href="01_chip_bs.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>', info(g.sequencing['low_submitted'].limitation),
        info('The alignment compares C and T calls at reference cytosine sites on '
             'H3K27me3-enriched fragments. Bisulfite separates the two parental '
             'sequence histories before PCR. The schematic shows both surviving '
             'strand classes and one representative copied interval.'),
        '<h2>From dA-tailed ChIP DNA to the low-size sequencing library</h2>',
        info('INFERRED — the local adapter stem follows the legacy Illumina Genomic DNA '
             'reference, with the study’s 5mC substitution. The ATDBio fork arms, '
             'exact LPX primers and their occupied sites remain open.'),
        workflow_panel(workflow_from_protocol_graph(
            g, 'low_library', stop_steps={'tail_cleanup_step'},
            omit_unchanged={
                'ligation_extract_step', 'ligation_cleanup_step', 'low_pre_qc',
                'low_epitect_bind_step', 'low_epitect_desalt_step', 'low_epitect_elute_step',
                'low_post_qc', 'low_pcr_split', 'low_column_bound_step', 'low_column_step',
                'low_assessment',
            })),
        '<details><summary>Full low-size preparation</summary>',
        info(SOURCE),
        info('The paired adapter window describes one insert end. The terminal EpiTect '
             'workup is inferred from the 09/2009 FFPE handbook.'),
        workflow_panel(workflow_from_protocol_graph(g, 'low_submitted')),
        '</details>',
        '<details><summary>Independent high-size library</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'high_submitted')),
        '</details>',
        '<details><summary>Reported sequencing and deposited length</summary>',
        read_spec_table((read_spec('Read 1', 36, 'Bisulfite-derived genomic fragment', 'include'),),
                        'The article reports 36 bases. SRR363943 stores fixed 35-base reads.'),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Low and high preparations have separate sequencing endpoints', set(g.sequencing), {'low_submitted', 'high_submitted'})
    c('Carrier is a spike-in, not an adapter or barcode', g.steps['add_carrier'].inputs[1].role, R.SPIKE_IN)
    c('Methylated adapter is installed before extraction and carrier addition',
      (g.steps['ligation_extract_step'].inputs[0].material, g.steps['add_carrier'].inputs[0].material),
      ('ligated', 'ligation_cleanup'))
    c('Analytical pre-PCR is not preparative bisulfite template', g.steps['low_bisulfite'].inputs[0].material, 'low_pre_qc_retained')
    c('Postconversion QC remains distinct from preparative PCR', g.steps['high_pcr_split'].inputs[0].material, 'high_post_qc_retained')
    c('Stored backup has an explicit nonsequencing fate', g.terminals['low_backup'].disposition, Disposition.STORED)
    c('End repair receives actual selected100ng ChIPDNA',g.steps['repair'].inputs[0].material,'chip_100ng')
    c('Source ATP derives from actual working buffer',g.producer_of('repair_buffer_atp').id,'repair_buffer_components')
    c('Diagnostic PCR material does not feed preparative template',g.steps['low_bisulfite'].inputs[0].material,'low_pre_qc_retained')
    c('Final analytical fractions are QC, not production library',tuple(g.terminals[k].disposition for k in ('low_gel_qc_result','low_quant_qc_result')),(Disposition.QC,Disposition.QC))
    c('Unassembled geometry prevents public completion', bool(g.publication_problems()))
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c.report()
