"""Published QuRIE-seq branches; source statements do not imply exact products."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
from chemdraw import (Construct, Scene, Segment, feature, protocol_graph_panels, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
    SequencingPlan, Terminal, Disposition, SourceDiscrepancy, SourceClaim, AnnotationSlot)
from page import head, info

PAGE_FILE='qurie.html'
SOURCE='https://doi.org/10.1016/j.crmeth.2021.100070; published STAR Methods and Supplementary Table S3'
RNA_GEO = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4952447'
PROTEIN_GEO = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4952455'
PE2_N6_AS_WRITTEN=il.PE_READ2_ARM+'NNNNN'
PE2_N6_ARM = Segment('PE2-N6 arm', il.PE_READ2_ARM)
PE2=il.P5+il.PE_READ2_PRIMER[1:23]
PE1_TAIL=il.TRUSEQ_READ1[3:19]
CUSTOM_READ1=il.PE_READ2_ARM[2:]
CUSTOM_INDEX=il.INDEX2_PRIMER_RC[:30]
CUSTOM_READ2=il.TRUSEQ_READ1[3:]
RNA_IVT_C=37
PROTEIN_IVT_C=50

def pe1():
    return Construct([Segment('P7',il.P7),
        Segment('six-base library index','N'*6,placeholder=True,
                feature=feature('qurie.sample','sample_index','unknown')),
        Segment('PE1 annealing arm',PE1_TAIL)],name='Source PE1 index-primer pattern')

def random_primer():
    return Construct([PE2_N6_ARM,
        Segment('five Ns printed in Table S3','N'*5,placeholder=True,inferred=True,note='Actual manufactured tract unresolved: five printed Ns versus randomhexamer/name and38bp column.')],
        name='PE2-N6 as printed; source name/length discrepancy unresolved')

def rna_rt_product():
    view = Scene()
    view.strand('RNA-branch cDNA', [
        PE2_N6_ARM,
        Segment('random priming tract, length unresolved', '[random tract]',
                placeholder=True, inferred=True),
        Segment('copied IVT RNA', '[cDNA insert]', placeholder=True),
    ], label='RNA-branch cDNA with source-defined PE2-N6 arm')
    return view


def rna_pe2_reference():
    """Local primer contact if the fixed RNA-branch RT arm has been copied."""
    template = Construct([Segment('Complement of the fixed RNA-branch RT arm',
                                  revcomp(PE2_N6_ARM.top), inferred=True)])
    primer = Construct([Segment('PE2 PCR primer', PE2)], name='Published PE2 PCR primer')
    extension = PrimerExtension(template, primer, 18,
                               'Conditional PE2 footprint on the complement of the printed RT arm.')
    if not extension.product().top().endswith(CUSTOM_READ1):
        raise ValueError('The regional PE2 product must retain the printed custom Read 1 tract.')
    return extension


def bead_primer_parts():
    return [
        Segment('Bead primer upstream regions', '[bead primer body]', placeholder=True),
        Segment('poly(dT) window', 'TTTTTT', note='Local repeat window; full tail length open'),
    ]


def barcode_views(*, copied=False):
    """Selected local contacts in the same droplet preparation."""
    view = Scene()
    for name, tail, copy in (
        ('mRNA', 'poly(A)', 'RNA-derived cDNA'),
        ('Antibody DNA tag', 'poly(dA)', 'Antibody-tag DNA copy'),
    ):
        view.strand(name, [
            Segment(name + ' body', '[template body]', placeholder=True),
            Segment(tail + ' window', 'AAAAAA', note='Local repeat window; full tail length open'),
        ], mod3='OH' if name == 'mRNA' else '')
        primer = bead_primer_parts()
        template_pair = ('poly(dT) window', tail + ' window')
        if copied:
            primer.append(Segment(copy + ' region', '[copied template]', placeholder=True))
        view.anneal(copy if copied else name + ' paired bead primer', primer, to=name,
                    pair=template_pair,
                    unpaired=tuple(part.name for part in primer if part.name != template_pair[0]),
                    label=copy if copied else 'Released bead primer')
    return view


def _one(g,key,label,kind,template,reagent,role,extra=()):
    reagent_kind={R.CATALYST:K.CATALYST,R.CONDITION:K.CONDITION,R.STRUCTURAL:K.OLIGO}[role]
    r=g.input(key+'_reagent',reagent,reagent_kind)
    out=g.product(key+'_product',label,K.MOLECULAR)
    g.react(key,label,kind,((template,R.TEMPLATE),(r,role),*extra),(out,))
    return out

def _cleanup(g,key,template,reagent,extra=()):
    selection=g.input(key+'_beads',reagent,K.SELECTION)
    kept=g.product(key+'_kept',key.replace('_',' ')+' retained material',K.MOLECULAR,
                   state=template.state)
    waste=g.product(key+'_waste',key.replace('_',' ')+' unretained material/reagents',K.WASTE)
    g.react(key,key.replace('_',' '),S.CLEANUP,
            ((template,R.TEMPLATE),(selection,R.SELECTION),*extra),(kept,waste))
    g.discard(waste,'Removed during this source-declared purification')
    return kept

def _inventory(g,key,label,items):
    """Co-present component views of a source-declared supply, never fresh stocks."""
    stock=g.input(key,label,K.MOLECULAR)
    parts=tuple(g.product(key+'_'+suffix,part_label,kind) for suffix,part_label,kind in items)
    g.react(key+'_components','View components of the same supply: '+label,
            S.GENERIC,((stock,R.TEMPLATE),),parts,changes_molecule=False)
    return parts

def _antibody_tags(g):
    antibodies = g.input('purified_antibodies', 'Source purified antibody panel', K.MOLECULAR)
    exchanged = _cleanup(g, 'antibody_buffer_exchange', antibodies,
                         'Source Zeba desalting column and bicarbonate buffer exchange')
    linker = g.input('antibody_linker', 'Source DBCO–disulfide–NHS linker', K.MOLECULAR)
    coupling = g.input('antibody_coupling_condition', 'Source NHS coupling conditions', K.CONDITION)
    modified = g.product('linker_antibodies', 'DBCO-modified antibody preparation', K.MOLECULAR)
    g.react('install_antibody_linker', 'Install the DBCO linker on the antibodies',
            S.CHEMICAL_CONVERSION,
            ((exchanged,R.TEMPLATE),(linker,R.STRUCTURAL),(coupling,R.CONDITION)), (modified,))
    cleared = _cleanup(g, 'antibody_linker_cleanup', modified,
                       'Source 30 kDa filter and PBS exchange')
    oligos = g.input('antibody_azide_oligos', 'Source 5′ azide DNA oligos; full orders unresolved', K.OLIGO)
    click = g.input('antibody_click_condition', 'Source copper-free conjugation conditions', K.CONDITION)
    linked = g.product('linked_antibodies', 'Antibody–DNA conjugation reaction products', K.MOLECULAR)
    g.react('attach_antibody_dna', 'Couple the azide DNA tags to the modified antibodies',
            S.CHEMICAL_CONVERSION,
            ((cleared,R.TEMPLATE),(oligos,R.STRUCTURAL),(click,R.CONDITION)), (linked,))
    conjugates = g.product('antibody_tags', 'Recovered DNA-conjugated antibodies; tag occupancy unresolved',
                           K.MOLECULAR)
    filtrate = g.product('antibody_oligo_filtrate', 'Excluded antibody conjugation workup fractions', K.WASTE)
    filt = g.input('antibody_oligo_filter', 'Source 100 kDa filtration and PBS buffer exchange', K.SELECTION)
    g.react('antibody_oligo_cleanup', 'Remove excess oligo and exchange the antibody conjugate buffer',
            S.CLEANUP, ((linked,R.TEMPLATE),(filt,R.SELECTION)), (conjugates,filtrate))
    g.discard(filtrate, 'Source-excluded filtrate; exact composition and yield unresolved')
    g.declare_reviewed_scope((
        'purified_antibodies', 'antibody_buffer_exchange_beads', 'antibody_buffer_exchange',
        'antibody_linker', 'antibody_coupling_condition', 'install_antibody_linker',
        'antibody_linker_cleanup_beads', 'antibody_linker_cleanup', 'antibody_azide_oligos',
        'antibody_click_condition', 'attach_antibody_dna', 'antibody_oligo_filter',
        'antibody_oligo_cleanup'), 'Defining STAR Methods, Antibody labeling, JATS line 285.')
    return conjugates

def _branch_finish(g,prefix,template,p1,p2):
    # Source explicitly consumes a qPCR aliquot to determine the final PCR cycles.
    reserve=g.product(prefix+'_pcr_input','Actual9.5uL retained template for '+prefix+' library PCR',K.MOLECULAR,
                      state=template.state)
    qc=g.product(prefix+'_qpcr','0.5 µL '+prefix+' qPCR calibration aliquot',K.MOLECULAR,
                 state=template.state)
    g.react(prefix+'_qpcr_split','Reserve aliquot for qPCR cycle determination',S.SPLIT,
            ((template,R.TEMPLATE),),(reserve,qc))
    source = 'Defining STAR Methods, mRNA and protein library preparation, lines 323 and 327.'
    def kapa_reaction(stage, mix_volume, water_volume):
        key = prefix + '_' + stage
        enzyme, nts, buffer = _inventory(
            g, key + '_kapa', f'{mix_volume} µL of 2× KAPA HiFi HotStart PCR mix', (
                ('enzyme', 'Polymerase component of this KAPA aliquot', K.CATALYST),
                ('nt', 'Nucleotide component of this KAPA aliquot', K.MOLECULAR),
                ('buffer', 'Buffer component of this KAPA aliquot', K.CONDITION)))
        water = g.input(key + '_water', f'{water_volume} µL nuclease-free water',
                        K.CONDITION, source=source)
        g.declare_reviewed_scope((key + '_water', key + '_kapa', key + '_kapa_components'),
                                 source)
        return ((enzyme, R.CATALYST), (nts, R.STRUCTURAL),
                (buffer, R.CONDITION), (water, R.CONDITION))

    def primer_reaction(stage, volume):
        key = prefix + '_' + stage
        mix = g.input(key + '_pe_mix', f'{volume} µL of PE1/PE2 primer mix (5 µM each)',
                      K.MOLECULAR, source=source)
        components = tuple(
            g.product(key + '_' + primer.id, primer.label + ' from this aliquot',
                      K.OLIGO, state=primer.state, source=source)
            for primer in (p1, p2)
        )
        g.react(key + '_pe_components', 'Identify the primer contributions in this aliquot',
                S.GENERIC, ((mix, R.TEMPLATE), (p1, R.STRUCTURAL), (p2, R.STRUCTURAL)),
                components, changes_molecule=False, source=source,
                reason='The primer patterns describe the components of the stated mix.')
        g.declare_reviewed_scope((mix.id, key + '_pe_components'), source)
        return tuple((component, R.STRUCTURAL) for component in components)

    analytical = (*kapa_reaction('analytical', 10, 6.5), *primer_reaction('analytical', 2))
    production_volume = 2 if prefix == 'rna' else 2.5
    production = (*kapa_reaction('production', 12.5, 0.5),
                  *primer_reaction('production', production_volume))
    dye = g.input(prefix+'_evagreen', 'EvaGreen dye for analytical qPCR', K.CONDITION)
    assay_mix = g.product(prefix+'_qpcr_product', prefix+' analytical qPCR reaction', K.MOLECULAR)
    g.react(prefix+'_run_qpcr', 'Run '+prefix+' calibration qPCR with KAPA, PE1/PE2 and EvaGreen',
            S.PCR, ((qc,R.TEMPLATE),*analytical,(dye,R.CONDITION)),
            (assay_mix,), geometry=PCRGeometry.unavailable(
                qc.state, reason='The calibration aliquot has the same unresolved primer geometry as the production template.'))
    signal = g.product(prefix+'_qpcr_signal', prefix+' qPCR fluorescence assessment', K.QC)
    cycles = g.product(prefix+'_cycle_count', prefix+' production cycle count selected by qPCR', K.CONDITION)
    g.react(prefix+'_assess_qpcr', 'Use '+prefix+' qPCR to choose the production cycle count',
            S.GENERIC, ((assay_mix,R.TEMPLATE),), (signal,cycles), changes_molecule=False)
    g.mark_terminal(Terminal(signal.id,Disposition.QC,'Analytical reaction readout used for cycle selection.'))
    g.declare_reviewed_scope(
        tuple(prefix+suffix for suffix in ('_evagreen','_run_qpcr','_assess_qpcr')),
        'Defining STAR Methods, mRNA and protein library preparation, calibration qPCR.')
    program = g.input(
        prefix + '_production_program',
        'Start with two cycles at 55 °C annealing, then use 65 °C annealing for the '
        'number of cycles chosen by qPCR. Finish with 72 °C extension.',
        K.CONDITION, source=source,
    )
    g.declare_reviewed_scope((program.id,), source)
    amplified=g.product(prefix+'_amplified',prefix+' PE1/PE2-amplified library material',K.MOLECULAR)
    g.react(prefix+'_pcr','Amplify '+prefix+' branch with PE1/PE2',S.PCR,
        ((reserve,R.TEMPLATE),*production,(cycles,R.CONDITION),(program,R.CONDITION)),(amplified,),
        geometry=PCRGeometry.unavailable(
            reserve.state,
            reason="The purified first-strand contribution is shown. Both occupied "
                   "primer sites and the complete amplified product remain unresolved."))
    ratio='0.7× AMPure XP' if prefix=='rna' else '1.2× AMPure XP'
    selection=g.input(prefix+'_final_beads',ratio,K.SELECTION)
    lib=g.product(prefix+'_library',prefix+' QuRIE-seq library',K.LIBRARY)
    waste=g.product(prefix+'_final_waste','Unretained '+prefix+' PCR/cleanup material',K.WASTE)
    g.react(prefix+'_final_cleanup','Purify '+prefix+' library',S.CLEANUP,
            ((amplified,R.TEMPLATE),(selection,R.SELECTION)),(lib,waste))
    g.discard(waste,'Removed with final library bead cleanup')
    assay=g.product(prefix+'_final_qc','Analytical material for Qubit/BioAnalyzer; amounts unassigned',K.QC)
    retained_lib=g.product(prefix+'_retained_library','Library retained after analytical QC selection',K.LIBRARY)
    g.react(prefix+'_qc_split','Reserve final-library analytical material',S.SPLIT,((lib,R.TEMPLATE),),(assay,retained_lib),changes_molecule=False)
    g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source final Qubit and BioAnalyzer characterization; aliquot sizes and detailed assay reactions outside this preparation model.'))
    contribution=g.product(prefix+'_pool_contribution','Selected '+prefix+' contribution for source joint sequencing pool',K.LIBRARY)
    remainder=g.product(prefix+'_library_remainder','Untransferred '+prefix+' library stock; amount unassigned',K.LIBRARY)
    g.react(prefix+'_select_pool','Select '+prefix+' library contribution',S.SPLIT,((retained_lib,R.TEMPLATE),),(contribution,remainder),changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Source joint sequencing does not imply whole-stock consumption. Contribution and residual amounts remain unassigned.'))
    return contribution

def protocol_graph():
    g=ProtocolGraph('QuRIE-seq — BJAB RNA and intracellular-protein branches',authority=SOURCE,representation='published_instance')
    cells=g.input('cells','BJAB cells after the source experimental stimulation',K.BIOLOGICAL,primary=True)
    dsp,spdp=_inventory(g,'fix_reagent','Actual source2xDSP/SPDP fixative mixture,5mM each in PBS',(
        ('dsp','DSP component of actual fixative supply',K.MOLECULAR),('spdp','SPDP component of actual fixative supply',K.MOLECULAR)))
    fixed=g.product('fix_product','Source reversibly fixed BJAB cells',K.MOLECULAR)
    fix_condition=g.input('fix_conditions','Source1hroomtemperature fixation',K.CONDITION)
    g.react('fix','DSP/SPDP reversible fixation',S.CROSS_LINKING,((cells,R.TEMPLATE),(dsp,R.STRUCTURAL),(spdp,R.STRUCTURAL),(fix_condition,R.CONDITION)),(fixed,))
    permeable=_one(g,'permeabilize','Tris quench and Triton permeabilization (combined source treatment)',S.PERMEABILIZATION,
                    fixed,'100mM Tris-HCl,150mM NaCl,0.1% TritonX100',R.CONDITION)
    conjugate=_antibody_tags(g)
    stained=g.product('stained','Cells immunostained with intracellular/surface antibody-DNA panel',K.MOLECULAR)
    block_ds,block_rnase,block_buffer=_inventory(g,'blocking_supply','Actual source prepared blocking mixture',(
        ('ds','Source0.2mg/ml dextran sulfate component',K.MOLECULAR),('rnase','Source0.5U/ml RNasin component',K.CATALYST),('buffer','Source0.5xprotein-free blocking buffer inPBS',K.CONDITION)))
    g.react('stain','Block and stain cells',S.BINDING,((permeable,R.TEMPLATE),(conjugate,R.STRUCTURAL),(block_ds,R.STRUCTURAL),(block_rnase,R.CATALYST),(block_buffer,R.CONDITION)),(stained,))
    washed=_cleanup(g,'cell_wash',stained,'Two blocking-buffer washes after staining; recover singlets')
    suspension_bsa,suspension_rnase,suspension_buffer=_inventory(g,'cell_suspension_supply','Actual post-wash cell suspension supply',(
        ('bsa','Source5mg/mlBSA component; carryover unassigned',K.MOLECULAR),('rnase','Source0.5U/mlRNasin component',K.CATALYST),('buffer','SourcePBS suspensionbuffer',K.CONDITION)))
    optiprep=g.input('optiprep','Source15percentv/vOptiprep just before encapsulation',K.MOLECULAR)
    resuspended=g.product('resuspended_cells','Washed cells in the source sorting suspension',K.MOLECULAR)
    g.react('resuspend_cells','Resuspend the washed cells before sorting',S.GENERIC,
        ((washed,R.TEMPLATE),(suspension_bsa,R.STRUCTURAL),(suspension_rnase,R.CATALYST),
         (suspension_buffer,R.CONDITION)),(resuspended,),changes_molecule=False)
    gate=g.input('singlet_gate','Source FACS Melody singlet selection',K.SELECTION)
    singlets=g.product('selected_singlets','Source sorted singlet suspension; yield unresolved',K.MOLECULAR)
    excluded=g.product('sort_remainder','Material excluded by the singlet sort',K.MOLECULAR)
    g.react('sort_singlets','Sort singlets from the resuspended cells',S.SELECTION,
        ((resuspended,R.TEMPLATE),(gate,R.SELECTION)),(singlets,excluded))
    g.mark_terminal(Terminal(excluded.id,Disposition.UNRESOLVED,
        'Composition, counts and subsequent handling of excluded material are unassigned.'))
    prepared=g.product('prepared_cells','Source singlet suspension prepared for encapsulation',K.MOLECULAR)
    g.react('prepare_cells','Prepare the sorted suspension with Optiprep before encapsulation',S.GENERIC,
        ((singlets,R.TEMPLATE),(optiprep,R.STRUCTURAL)),(prepared,),changes_molecule=False)
    bead=g.input('bead_primers','Source purchased 1CellBio primer-loaded gel beads; exact bead revision and primer architecture unresolved',K.MOLECULAR)
    rt,dtt,rnaseout,rt_buffer=_inventory(g,'superscript','Actual sourceRTinlet mixture:1.3xRTpremix/MgCl2/DTT/RNaseOUT/SuperScriptIII/water',(
        ('enzyme','SuperScriptIII component of sourceRTinlet supply',K.CATALYST),
        ('dtt','DTT component of same sourceRTsupply',K.MOLECULAR),
        ('rnaseout','RNaseOUT component of same sourceRTsupply',K.CATALYST),
        ('buffer','RTpremix/MgCl2/buffer classes of same supply; other components unassigned',K.CONDITION)))
    oil=g.input('droplet_oil','Actual HFE7500 oil/RANsurfactant source continuous phase',K.CONDITION)
    droplets=g.product('droplets','Aggregate source cell/bead/RT droplet collection; occupancy/multiplicity unassigned',K.MOLECULAR)
    continuous=g.product('continuous_phase','Continuous emulsion phase and unencapsulated material; composition/amounts unassigned',K.MOLECULAR)
    g.react('partition','Co-encapsulate cells, loaded beads and RTsupply before reduction',S.PARTITION,
        ((prepared,R.TEMPLATE),(bead,R.STRUCTURAL),(dtt,R.STRUCTURAL),(rt,R.CATALYST),(rnaseout,R.CATALYST),(rt_buffer,R.CONDITION),(oil,R.CONDITION)),(droplets,continuous),changes_molecule=False,
        reason='Source2nl droplet collection interface. Component ports are co-present views of the same RTinlet supply, not independent additions or duplicated stocks; cell/bead occupancy and exact arrays unassigned.')
    reduced=g.product('reduce_product','Source DTT-treated material within droplets; exact crosslink products unassembled',K.MOLECULAR)
    reduction_condition=g.input('reduce_conditions','DTT already present in droplets; precise reduction kinetics unassigned',K.CONDITION)
    g.react('reduce','Reduce source disulfide crosslinks after emulsification',S.CHEMICAL_CONVERSION,((droplets,R.TEMPLATE),(dtt,R.STRUCTURAL),(reduction_condition,R.CONDITION)),(reduced,),reason='DTT is already co-present from the sourceRTsupply; not freshly added to sealed droplets. Exact reduced protein/linker products remain unassembled.')
    uv=g.input('uv','8minUV exposure at10mW/cm² after emulsification',K.CONDITION)
    barcoding_source = 'Published STAR Methods, Microfluidic single-cell barcoding, p. e4'
    primer_state = Scene()
    primer_state.strand('bead primer', bead_primer_parts(),
                        label='Regional view of the released bead primer')
    primers = g.product('released_primers', 'Released source bead primers; upstream regions open',
                         K.OLIGO, state=primer_state)
    photo_material = g.product('photoreleased_material', 'Co-present droplet cell and bead material',
                               K.MOLECULAR)
    g.react('release_primers', 'Light releases bead primers within each droplet',
            S.CHEMICAL_CONVERSION, ((reduced, R.TEMPLATE), (uv, R.CONDITION)),
            (primers, photo_material), source=barcoding_source)
    primed = g.product('barcode_primed_mix', 'Droplet material with selected primed RNA and DNA '
                       'templates; regional views shown', K.MOLECULAR, state=barcode_views())
    carried_primer = g.product('barcode_carried_primer', 'Same bead primers carried through annealing',
                               K.OLIGO, state=primers.state)
    g.react('anneal_barcode_primers', 'Released bead primers pair with mRNA and antibody tags',
            S.HYBRIDIZATION, ((photo_material, R.TEMPLATE), (primers, R.STRUCTURAL)),
            (primed, carried_primer), source=barcoding_source)
    copied = g.product('barcoded_mix', 'Barcoded RNA-derived cDNA and antibody-tag DNA copies '
                       'in the same droplet preparation', K.MOLECULAR,
                       state=barcode_views(copied=True))
    g.react('barcode', 'Bead-primer extension copies the RNA and DNA tags',
            S.REVERSE_TRANSCRIPTION, ((primed, R.TEMPLATE), (carried_primer, R.STRUCTURAL),
                                       (rt, R.CATALYST), (rnaseout, R.CATALYST),
                                       (rt_buffer, R.CONDITION)), (copied,), source=barcoding_source)
    breaker = g.input('emulsion_breaker', 'Perfluorooctanol followed by HFE-7500', K.CONDITION)
    broken = g.product('broken_emulsion', 'Broken post-RT emulsion before frozen storage and thaw',
                       K.MOLECULAR, state=copied.state)
    g.react('break_emulsion', 'Break the post-RT emulsion', S.GENERIC,
            ((copied, R.TEMPLATE), (continuous, R.TEMPLATE), (breaker, R.CONDITION)),
            (broken,), changes_molecule=False)
    centrifugation = g.input('post_rt_centrifugation', 'Thaw and centrifuge to pellet cell debris', K.CONDITION)
    aqueous = g.product('post_rt_aqueous', 'Recovered upper aqueous layer containing both library precursors',
                        K.MOLECULAR, state=broken.state)
    oil_waste = g.product('post_rt_oil', 'Bottom fluorinated oil layer', K.WASTE)
    debris = g.product('post_rt_debris', 'Sedimented cell debris', K.WASTE)
    g.react('recover_aqueous', 'Recover the upper aqueous layer after thaw and centrifugation',
            S.CLEANUP, ((broken, R.TEMPLATE), (centrifugation, R.CONDITION)),
            (aqueous, oil_waste, debris), changes_molecule=False)
    g.discard(oil_waste, 'The bottom layer is excluded from the aqueous transfer')
    g.discard(debris, 'The pellet is excluded from the aqueous transfer')
    recovered = _cleanup(g, 'recover', aqueous, 'Spin-X column purification of the recovered aqueous material')
    exo=_one(g,'exo','Exonuclease I treatment:37°C30min',S.DIGESTION,recovered,'Exonuclease I in FastDigest buffer',R.CATALYST)
    fractionator=g.input('fractionator','0.6× AMPure XP size separation',K.SELECTION)
    rna=g.product('rna_fraction','Long RNA-derived material retained on beads',K.MOLECULAR)
    protein=g.product('protein_fraction','Short antibody-derived material retained in supernatant',K.MOLECULAR)
    g.react('fractionate','Retain both RNA and protein size fractions',S.SPLIT,
            ((exo,R.TEMPLATE),(fractionator,R.SELECTION)),(rna,protein))
    p1=g.input('pe1','PE1 with six-base sample/library index',K.OLIGO,state=pe1())
    p2=g.input('pe2','PE2 primer',K.OLIGO,state=Construct([Segment('PE2',PE2)]))
    sss_buffer=g.input('rna_sss_buffer','2 µL of 10× second-strand buffer with 17 µL sample, '
                       'held at 16 °C for 1.5 h and then 65 °C for 20 min; exact buffer composition unassembled',
                       K.CONDITION)
    ds=_one(g,'rna_sss','Synthesize the second DNA strand',S.EXTENSION,rna,'Actualsource1uLNEBNextSSSenzyme; molecular formulation unassembled',R.CATALYST,extra=((sss_buffer,R.CONDITION),))
    rna_t7,rna_nt,rna_buf=_inventory(g,'rna_ivt_reagent','Actual60uL RNAbranchHiScribeT7IVTmixture',(
        ('enzyme','Source10xdilutedT7RNApolymerasemix',K.CATALYST),('nt','SourceATP/CTP/GTP/UTP,10mM each',K.MOLECULAR),('buffer','Source 1× IVT reaction buffer; 37 °C for 15 h',K.CONDITION)))
    rna_ivt=g.product('rna_ivt_product','RNAbranch IVTproduct; wholepromoter/template unassembled',K.MOLECULAR)
    g.react('rna_ivt','Transcribe the double-stranded DNA with T7 polymerase',S.TRANSCRIPTION,((ds,R.TEMPLATE),(rna_t7,R.CATALYST),(rna_nt,R.STRUCTURAL),(rna_buf,R.CONDITION)),(rna_ivt,))
    rna_clean=_cleanup(g,'rna_ivt_cleanup',rna_ivt,'1.3× AMPure XP')
    fragmented = _one(g, 'rna_fragment', 'Fragment the amplified RNA',
                      S.FRAGMENTATION, rna_clean, '10× RNA Fragmentation Reagent; 70 °C for 3 min', R.CONDITION)
    stop_solution, stop_beads = _inventory(
        g, 'rna_fragment_stop_mix', 'Source STOP mix containing water, STOP solution and AMPure XP',
        (('solution', 'STOP solution in the cleanup mixture; cool on ice before addition', K.CONDITION),
         ('beads', 'AMPure XP in the same STOP mixture', K.SELECTION)))
    stopped = g.product('rna_fragment_stopped', 'Quenched RNA fragments with the STOP mixture added',
                        K.MOLECULAR)
    g.react('rna_fragment_stop', 'Quench RNA fragmentation', S.QUENCHING,
            ((fragmented, R.TEMPLATE), (stop_solution, R.CONDITION)), (stopped,))
    rna_fragment_clean = g.product('rna_fragment_cleanup_kept', 'Recovered RNA fragments', K.MOLECULAR)
    elution = g.input('rna_fragment_elution', 'Elute in 8 µL nuclease-free water', K.CONDITION)
    fragment_waste = g.product('rna_fragment_cleanup_waste', 'Excluded bead cleanup fractions', K.WASTE)
    g.react('rna_fragment_cleanup', 'Recover fragmented RNA using the AMPure XP in the STOP mix',
            S.CLEANUP, ((stopped, R.TEMPLATE), (stop_beads, R.SELECTION), (elution, R.CONDITION)),
            (rna_fragment_clean, fragment_waste))
    g.discard(fragment_waste, 'Removed during source-declared RNA recovery')
    random=g.input('pe2_n6','PE2-N6 as printed; effective N count unresolved',K.OLIGO,state=random_primer())
    prime=g.input('primescript_enzyme','Actual separate PrimeScriptRTenzyme supply; allocationviews for two branch RTreactions',K.CATALYST)
    prime_nt=g.input('primescript_nt','Actual separate dNTP supply; source1uL10nM each perRT, printed wording retained',K.MOLECULAR)
    prime_buffer=g.input('primescript_buffer','Actual separate5xPrimeScriptbuffer stock,4uL perRT',K.CONDITION)
    prime_rnase=g.input('primescript_rnaseout','Actual separate RNaseOUTstock,1uL perRT',K.CATALYST)
    preheat_source = 'Published QuRIE-seq STAR Methods, mRNA and Protein libraries preparation'
    preheat = g.input('primescript_preheat', 'Source primer setup at 70 °C for 3 minutes, then cooling on ice',
                      K.CONDITION, source=preheat_source)
    rna_priming = g.product('rna_rt_setup', 'Fragmented RNA, PE2-N6 and dNTPs before RT',
                            K.MOLECULAR, state=rna_fragment_clean.state)
    rna_heated_primer = g.product('rna_heated_primer', 'PE2-N6 already in the RT preparation',
                                   K.OLIGO, state=random.state)
    rna_heated_nt = g.product('rna_heated_nt', 'dNTPs already in the RT preparation', K.MOLECULAR)
    g.react('rna_preheat_rt', 'Prepare the RNA and primer mixture for reverse transcription',
            S.THERMAL_TREATMENT,
            ((rna_fragment_clean, R.TEMPLATE), (random, R.STRUCTURAL),
             (prime_nt, R.STRUCTURAL), (preheat, R.CONDITION)), (rna_priming, rna_heated_primer, rna_heated_nt),
            changes_molecule=False, source=preheat_source)
    rna_cdna=g.product('rna_cdna','Random-primed cDNA from amplified RNA',K.MOLECULAR,
                       state=rna_rt_product())
    g.react('rna_rt','INFERRED — the fixed PE2 arm precedes the random tract and copied cDNA',S.REVERSE_TRANSCRIPTION,
        ((rna_priming,R.TEMPLATE),(rna_heated_primer,R.STRUCTURAL),(prime,R.CATALYST),(rna_heated_nt,R.STRUCTURAL),(prime_buffer,R.CONDITION),(prime_rnase,R.CATALYST)),(rna_cdna,))
    rna_rt_clean=_cleanup(g,'rna_rt_cleanup',rna_cdna,'1.2× AMPure XP')
    rna_contribution=_branch_finish(g,'rna',rna_rt_clean,p1,p2)
    prot_t7,prot_nt,prot_buf=_inventory(g,'protein_ivt_reagent','Actual60uL proteinbranchHiScribeT7IVTmixture',(
        ('enzyme','Source10xdilutedT7RNApolymerasemix',K.CATALYST),('nt','SourceexplicitATP/CTP/GTP/UTP10mM each; prose saysdNTP, sugar-class wording conflict preserved',K.MOLECULAR),('buffer','Source1xIVTreactionbuffer',K.CONDITION)))
    protein_ivt=g.product('protein_ivt_product','Proteinbranch IVTproduct; fullpromoter/template unassembled',K.MOLECULAR)
    g.react('protein_ivt','Proteinbranch T7IVT50C15h as published',S.TRANSCRIPTION,((protein,R.TEMPLATE),(prot_t7,R.CATALYST),(prot_nt,R.STRUCTURAL),(prot_buf,R.CONDITION)),(protein_ivt,))
    protein_clean=_cleanup(g,'protein_ivt_cleanup',protein_ivt,'1.5× AMPure XP; elute20µL')
    backup=g.product('protein_backup','10µL post-IVT protein backup at−80°C',K.MOLECULAR)
    protein_rt_input=g.product('protein_rt_input','10µL post-IVT protein material for RT',K.MOLECULAR)
    g.react('protein_backup_split','Retain post-IVT protein backup',S.SPLIT,
            ((protein_clean,R.TEMPLATE),),(backup,protein_rt_input))
    g.mark_terminal(Terminal(backup.id,Disposition.STORED,'Source explicitly stores half of the20µL eluate at−80°C'))
    specific=g.input('protein_rt_primers','PE2-NNNN-Next1 and PE2-NNNN-BioHash2; full designs unassigned',K.OLIGO)
    protein_priming = g.product('protein_rt_setup', 'Reporter RNA, sequence-specific primers and dNTPs before RT',
                                K.MOLECULAR, state=protein_rt_input.state)
    protein_heated_primer = g.product('protein_heated_primer', 'Next1/BioHash2 primer mix already in the RT preparation',
                                   K.OLIGO, state=specific.state)
    protein_heated_nt = g.product('protein_heated_nt', 'dNTPs already in the RT preparation', K.MOLECULAR)
    g.react('protein_preheat_rt', 'Heat the assembled reporter primer mixture and cool it on ice',
            S.THERMAL_TREATMENT,
            ((protein_rt_input, R.TEMPLATE), (specific, R.STRUCTURAL),
             (prime_nt, R.STRUCTURAL), (preheat, R.CONDITION)), (protein_priming, protein_heated_primer, protein_heated_nt),
            changes_molecule=False, source=preheat_source)
    g.declare_reviewed_scope((preheat.id, 'rna_preheat_rt', 'protein_preheat_rt'), preheat_source)
    protein_first_strand = Scene()
    protein_first_strand.strand('Protein-branch cDNA', [
        Segment('PE2-derived 5′ region', '[shared PE2-derived region]', placeholder=True),
        Segment('Four-N spacer in the source primer names', 'N' * 4, placeholder=True),
        Segment('Reporter-selective 3′ RT arm', '[Next1 or BioHash2 arm]', placeholder=True),
        Segment('Copied reporter RNA', '[cDNA]', placeholder=True),
    ])
    protein_first_strand.note('Protein-branch cDNA', 'The published Methods identify two '
                              'PE2-NNNN reporter-specific RT primers. Their full ordered '
                              'sequences and strand-specific PCR contacts remain open.')
    protein_cdna=g.product('protein_cdna','Sequence-primed cDNA of amplified protein reporters',K.MOLECULAR,
                           state=protein_first_strand)
    g.react('protein_rt','Protein-branch sequence-specific RT',S.REVERSE_TRANSCRIPTION,
            ((protein_priming,R.TEMPLATE),(protein_heated_primer,R.STRUCTURAL),(prime,R.CATALYST),(protein_heated_nt,R.STRUCTURAL),(prime_buffer,R.CONDITION),(prime_rnase,R.CATALYST)),(protein_cdna,))
    protein_rt_clean=_cleanup(g,'protein_rt_cleanup',protein_cdna,'1.5× AMPure XP')
    protein_contribution=_branch_finish(g,'protein',protein_rt_clean,p1,p2)
    pooled=g.product('pooled','Distinct selected RNA/protein libraries for source joint sequencing; sample multiplicity unassigned',K.LIBRARY)
    g.react('pool','Pool source RNA/protein library contributions without concatenation',S.POOL,((rna_contribution,R.TEMPLATE),(protein_contribution,R.TEMPLATE)),(pooled,),changes_molecule=False)
    loading=g.product('loading_aliquot','Selected sequencing loading aliquot; amount unassigned',K.LIBRARY)
    remainder=g.product('pool_remainder','Untransferred sequencing pool stock; amount unassigned',K.LIBRARY)
    g.react('select_loading','Select joint sequencing loading aliquot',S.SPLIT,((pooled,R.TEMPLATE),),(loading,remainder),changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Sequencing does not imply consumption of the entire library pool.'))
    g.sequence(loading, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        limitation='Qualified RNA and protein libraries were sequenced together on a NextSeq 500. '
                   'GSE162461 reports biological Read 1 and identifier Read 2 files for both '
                   'branches. Table S3 lists a custom index primer. Instrument cycles, '
                   'index acquisition and exact native primer sites remain open.'))
    g.declare_reviewed_scope((
        'reduce_conditions','fix_conditions','fix_reagent_components','blocking_supply','cell_suspension_supply','resuspend_cells','singlet_gate','sort_singlets','optiprep','prepare_cells','droplet_oil','partition','superscript_components','rna_ivt_reagent_components','protein_ivt_reagent_components','primescript_enzyme','primescript_nt','primescript_buffer','primescript_rnaseout','rna_sss_buffer','blocking_supply_components','cell_suspension_supply_components',
        'rna_qc_split','rna_final_qc','rna_select_pool','rna_library_remainder',
        'protein_qc_split','protein_final_qc','protein_select_pool','protein_library_remainder','pool','select_loading','pool_remainder','loading_aliquot',
        'cells','fix_reagent','fix_product','fix','permeabilize_reagent','permeabilize_product','permeabilize',
        'antibody_tags','stained','stain','cell_wash_beads','cell_wash_kept','cell_wash_waste','cell_wash',
        'reduce_product','reduce','bead_primers','uv','released_primers','release_primers',
        'superscript','barcode_primed_mix','barcode_carried_primer','anneal_barcode_primers',
        'barcoded_mix','barcode','emulsion_breaker','break_emulsion',
        'post_rt_centrifugation','recover_aqueous','recover_beads','recover_kept','recover_waste','recover',
        'exo_reagent','exo_product','exo','fractionator','rna_fraction','protein_fraction','fractionate','pe1','pe2',
        'rna_sss_reagent','rna_sss_product','rna_sss','rna_ivt_reagent','rna_ivt_product','rna_ivt',
        'rna_ivt_cleanup_beads','rna_ivt_cleanup_kept','rna_ivt_cleanup_waste','rna_ivt_cleanup',
        'rna_fragment_reagent','rna_fragment_product','rna_fragment','rna_fragment_stop_mix',
        'rna_fragment_stop_mix_components','rna_fragment_stop_mix_solution','rna_fragment_stop_mix_beads',
        'rna_fragment_stopped','rna_fragment_stop',
        'rna_fragment_cleanup_kept','rna_fragment_cleanup_waste','rna_fragment_cleanup','rna_fragment_elution','pe2_n6',
        'rna_cdna','rna_rt','rna_rt_cleanup_beads','rna_rt_cleanup_kept','rna_rt_cleanup_waste','rna_rt_cleanup',
        'rna_pcr_input','rna_qpcr','rna_qpcr_split','rna_amplified','rna_pcr','rna_final_beads',
        'rna_library','rna_final_waste','rna_final_cleanup','protein_ivt_reagent','protein_ivt_product','protein_ivt',
        'protein_ivt_cleanup_beads','protein_ivt_cleanup_kept','protein_ivt_cleanup_waste','protein_ivt_cleanup',
        'protein_backup','protein_rt_input','protein_backup_split','protein_rt_primers','protein_cdna','protein_rt',
        'protein_rt_cleanup_beads','protein_rt_cleanup_kept','protein_rt_cleanup_waste','protein_rt_cleanup',
        'protein_pcr_input','protein_qpcr','protein_qpcr_split','protein_amplified','protein_pcr',
        'protein_final_beads','protein_library','protein_final_waste','protein_final_cleanup'),SOURCE)
    g.annotate(SourceDiscrepancy(target='pe2_n6',title='PE2-N6 name/length and printed sequence differ',
        claims=(SourceClaim('Main RNA-library Methods and TableS3 name/length','Random hexamer/PE2-N6; Table length38bp.'),
                SourceClaim('Published rendered TableS3,PDF14,printed13','32-base arm followed by five printed Ns:37 characters.')),
        model_choice='Preserve five Ns as written; do not claim effective priming geometry.',
        evidence='Original rendered table inspected; this is not a text-extraction-only discrepancy.',
        uncertainty='Actual manufactured N count/order is unresolved; source follow-up remains open.',slot=AnnotationSlot.BEFORE_WORKFLOW))
    return g.require_publishable()

def render_page():
    from chemdraw import panel
    from protocol_views import assemble_page, OligoSection, OligoEntry
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['loading_aliquot']
    reference = rna_pe2_reference()
    readout = read_spec_table((
        read_spec('Read 1', 'unassigned', 'Transcript sequence in the RNA library. '
                  'Antibody tag in the reporter library (35 bases reported in GEO).', 'include'),
        read_spec('Index 1 (i7)', 'unassigned', 'PE1 library index; separate index acquisition is open', 'undetermined'),
        read_spec('Read 2', 'unassigned', 'Two cell barcode parts with an intervening adapter '
                  'and a UMI (51 bases reported in GEO).', 'extract'),
    ), 'Read file descriptions for the matching 0-minute BJAB RNA and reporter samples.')
    return assemble_page(graph, [
        head('QuRIE-seq — intracellular protein and RNA'),
        '<div class="wrap" data-protocol-complete="true"><h1>QuRIE-seq</h1>',
        '<p>The selected BJAB preparation captures endogenous RNA and DNA-tagged '
        'antibody reporters in the same droplet. Size selection separates the '
        'branches for amplification before they rejoin for sequencing.</p>',
        info('<a href="https://doi.org/10.1016/j.crmeth.2021.100070">'
             'Published STAR Methods and Supplementary Table S3</a>. '
             'Local repeat contacts are inferred. Full reporter, bead and library '
             'strand sequences and native occupancy remain unassigned.'),
        '<p><a href="01_qurie_seq.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>', readout,
        info(plan.limitation + f' <a href="{RNA_GEO}">RNA sample</a> · '
             f'<a href="{PROTEIN_GEO}">Reporter sample</a>'),
        '<p>The reporter metadata describes random and Nextera-derived sequence with the '
        'barcode in Read 1. Its processing entry describes an 8-base sequence retained for '
        'counting. The exact raw-read barcode coordinates remain open.</p>',
        '<h2>Shared droplet barcoding and separate library branches</h2>',
        '<p>Size selection retains the long RNA-derived fraction on beads and the short '
        'antibody-tag fraction in the supernatant. Both branches use T7 amplification '
        'and go into separate reverse transcription and PCR. Their selected libraries '
        'join for sequencing as separate molecules.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'loading_aliquot', stop_steps={'reduce'},
            omit_unchanged={'break_emulsion', 'recover_aqueous', 'recover',
                            'rna_rt_cleanup', 'rna_qpcr_split'}),
            caption='Barcoded droplet material through the RNA route to the sequencing pool'),
        AnnotationSlot.BEFORE_WORKFLOW,
        '<details><summary>Reporter library from the short DNA-tag fraction</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'protein_library', stop_steps={'fractionate'})),
        '<p>The protein-IVT Methods call the supply dNTPs but list ATP, CTP, GTP '
        'and UTP. The model uses the listed ribonucleotides. The printed 10 nM '
        'per dNTP in the RT description remains unresolved.</p>',
        '</details>',
        '<details><summary>Full droplet preparation, library branches and QC</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Conditional PE2 contact in the RNA library</summary>',
        panel(reference.rows(), caption='INFERRED — PE2 matches a local copy of the fixed RT arm'),
        '<p>The 3′ end of PE2 matches an 18-base interval if the RT arm is copied. '
        'Extension across the remaining arm would preserve the custom Read 1 interval. '
        'The other PCR contact and the native duplex remain unassigned.</p>',
        '</details>',
        '<details><summary>Printed primer orders and branch notes</summary>',
        OligoSection('Printed primer orders', (
            OligoEntry('PE1 index pattern', tuple(pe1())),
            OligoEntry('PE2', (Segment('PE2', PE2),)),
            OligoEntry('PE2-N6 exactly as printed', tuple(random_primer())),
            OligoEntry('Custom Read 1', (Segment('CustomRead1', CUSTOM_READ1),)),
            OligoEntry('Custom index', (Segment('CustomIndex', CUSTOM_INDEX),)),
            OligoEntry('Custom Read 2', (Segment('CustomRead2', CUSTOM_READ2),)),
        ), note_html='Table S3 prints these primer orders. The six-base PE1 sample '
                     'index member and occupied contacts remain unassigned.'),
        '<p>The two branches use separate IVT conditions (RNA 37 °C and protein '
        '50 °C). The protein branch retains half of the 20 µL post-IVT eluate as '
        'backup. Both branches allocate 0.5 µL for qPCR and 9.5 µL for PCR.</p>',
        '</details>',
        '</div>',
    ])


def selftest():
    import gzip
    from checks import Check
    c=Check();g=protocol_graph()
    c('Both source library contributions reach a joint sequencing pool',len(g.sequencing),1)
    c('Post-IVT protein backup retained',g.terminals['protein_backup'].disposition,Disposition.STORED)
    c('Both qPCR and final characterization fractions accounted',sum(t.disposition is Disposition.QC for t in g.terminals.values()),4)
    c('Source branch-specific IVT temperatures retained',(RNA_IVT_C,PROTEIN_IVT_C),(37,50))
    from storage import sources_root
    f=sources_root()/Path(__file__).resolve().parents[1].name/'j.crmeth.2021.100070_supp_mmc1.pdf.txt'
    if f.exists():
        text=''.join(f.read_text().split())
        for seq in (PE2,CUSTOM_READ1,CUSTOM_INDEX,CUSTOM_READ2):c('Published TableS3 transcription '+seq,seq in text)
        row=f.read_text().split('PE2-N6',1)[1].split('PE1',1)[0]
        c('Source PE2-N6 arm and printed five-N line',il.PE_READ2_ARM in row and 'NNNNN' in row.splitlines())
    else:c.skip('Published primer transcription','External supplement unavailable')
    metadata = f.parent / 'GSE162461_family.soft.gz'
    if metadata.exists():
        with gzip.open(metadata, 'rt') as handle:
            samples = {entry.splitlines()[0]: entry for entry in handle.read().split('^SAMPLE = ')[1:]}
        for accession, suffix in (('GSM4952447', 'RNA'), ('GSM4952455', 'PROT')):
            entry = samples[accession]
            c(f'{accession} read-role statements on the matched 0-minute library',
              (f'!Sample_title = BJABs 0 min aIg {suffix}' in entry,
               'R1 biological read and R2 metadata read' in entry,
               'R2 includes barcode1+adaptor+barcode2+UMI and it is 51 bp' in entry),
              (True, True, True))
    else:
        c.skip('Matched BJAB read-role metadata', 'External GEO SOFT file unavailable')
    c('uncertain manufactured PE2-N6 tract defaults to inferred',list(random_primer())[-1].inferred,True)
    c('DTT reduction follows physical encapsulation',g._producer[g.steps['reduce'].inputs[0].material],'partition')
    c('protein backup cannot be pooled',g._consumers['protein_backup'],[])
    c('pool combines actual separate branch contributions',[p.material for p in g.steps['pool'].inputs],['rna_pool_contribution','protein_pool_contribution'])
    c('same actual RTstock supplies components',[p.material for p in g.steps['superscript_components'].inputs],['superscript'])
    c('IVT consumes explicit source ribonucleotide inventories',[any(p.material==b+'_ivt_reagent_nt' and p.role is R.STRUCTURAL for p in g.steps[b+'_ivt'].inputs) for b in ('rna','protein')],[True,True])
    c('untransferred joint pool survives loading',g.terminals['pool_remainder'].disposition,Disposition.UNRESOLVED)
    c.report(exit_on_fail=True)
