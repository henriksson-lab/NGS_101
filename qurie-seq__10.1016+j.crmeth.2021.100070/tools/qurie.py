"""Published QuRIE-seq branches; source statements do not imply exact products."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, protocol_graph_panels, revcomp, workflow_panel)
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DetailView, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
    SequencingPlan, Terminal, Disposition, SourceDiscrepancy, SourceClaim, AnnotationSlot)
from page import head, info
from protocol_model import role
import seqprimers as sp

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

TABLE_S3 = "Rivello et al. published Supplementary Table S3, printed p. 13"
REPORTER_REFERENCE = (
    "Rivello et al. bioRxiv v1 supplement Table S3, printed p. 25. "
    "Final STAR Methods retain the same named protein RT primers and supplier."
)
REPORTER_ARMS = {
    "Next1": "GATGTGTATAAGAGAC",
    "BioHash2": "CGTGTGCTCTTCCGAT",
}
PRIMER_SCOPE = (
    "An inferred product compatible with final Table S3. PE1's 16-base tail binds within "
    "the complement of custom Read 2. A reciprocal copy of the fixed RT arm supplies the PE2 site."
)
IDENTIFIERS = tuple(
    role(label, molecular_feature=feature(key, kind, "unknown", group="qurie.cell") if kind else None,
         inferred=True)
    for label, key, kind in (
        ("Cell barcode 1", "qurie.bc1", "cell_barcode"),
        ("Intervening adapter", "qurie.linker", None),
        ("Cell barcode 2", "qurie.bc2", "cell_barcode"),
        ("UMI", "qurie.umi", "umi"),
    )
)
PRIMERS = (
    sp.custom("Read 1", "Custom Read 1", CUSTOM_READ1, TABLE_S3),
    sp.custom("Index 1 (i7)", "Custom Index", CUSTOM_INDEX, TABLE_S3),
    sp.custom("Read 2", "Custom Read 2", CUSTOM_READ2, TABLE_S3),
)

def pe1():
    return Construct([Segment('P7',il.P7),
        Segment('six-base library index','N'*6,placeholder=True,
                feature=feature('qurie.sample','sample_index','unknown')),
        Segment('PE1 annealing arm',PE1_TAIL)],name='Source PE1 index-primer pattern')

# Table S3 prints the 32-base arm with five Ns, but names the primer PE2-N6,
# gives its length as 38 bp (32 + 6) and the Methods call it a random hexamer.
# The model uses the six-base tract supported by name, length and Methods.
PE2_N6_ARM_LENGTH_CHECK = len(il.PE_READ2_ARM) + 6
if PE2_N6_ARM_LENGTH_CHECK != 38:
    raise ValueError('PE2-N6 arm plus N6 no longer matches the printed 38-bp length')


def random_primer():
    return Construct([PE2_N6_ARM,
        Segment('random hexamer N6','N'*6,placeholder=True,inferred=True,
                note='Six Ns from the PE2-N6 name, the 38-bp Table S3 length and the Methods random hexamer; Table S3 prints five.')],
        name='PE2-N6 random-hexamer RT primer')


# Table S1 prints the 8-base antibody barcode of each of the 13 DNA-tagged
# antibodies. Rivello et al. do not print the rest of the 5′-azide tag order.
AB_BARCODES = ('CAATCCCT', 'GTCCAGGC', 'TGTGTATA', 'AGGATCGA', 'CACGATTC', 'GTATCGAG', 'TCTCGACT',
               'ACCCGCAC', 'CATGCGTA', 'GTGATAGT', 'TGATATCG', 'AGGGCGTT', 'CTATACGC')
AB_TABLE = 'Rivello et al. published Supplementary Table S1, Ab barcode sequence column'


def antibody_tag():
    scene = Scene()
    scene.strand('tag', [
        role('5′ tag region; order not printed'),
        Segment('8-base Ab barcode', 'N' * 8, 'cbc', placeholder=True, length_bp=8,
                feature=feature('qurie.ab_barcode', 'feature_barcode', 'whitelist',
                                whitelist=AB_TABLE + ': ' + ', '.join(AB_BARCODES))),
        role('3′ tag region with poly(dA); order and length not printed'),
    ], label='5′-azide antibody tag (Table S1 barcode; other bases not printed)', mod5='azide')
    return scene


def pe2():
    return Construct([Segment("PE2 PCR primer", PE2, "p5")], name="Published PE2 PCR primer")


def reporter_primer(kind):
    return [
        PE2_N6_ARM,
        Segment("Reporter RT N4", "N" * 4, placeholder=True, inferred=True),
        Segment(kind + " reference RT contact", REPORTER_ARMS[kind], inferred=True),
    ]


def reporter_primer_mix():
    scene = Scene()
    for kind in REPORTER_ARMS:
        scene.strand(kind, reporter_primer(kind), label=kind + " v1 order reference")
    return scene


def candidate_rt_product(kind):
    if kind == "rna":
        start = [PE2_N6_ARM, role("RNA random priming tract, length open", inferred=True),
                 role("Transcript cDNA")]
    else:
        start = [*reporter_primer(kind), role("Copied reporter including 8-base Ab barcode")]
    return Construct([
        *start, *complement_segments(IDENTIFIERS),
        Segment("Read 2 arm complement", CUSTOM_INDEX, "r2", inferred=True),
    ], name=kind + " compatible post-IVT first strand")


def rt_product(branch):
    scene = Scene()
    for kind in (("rna",) if branch == "rna" else REPORTER_ARMS):
        candidate = candidate_rt_product(kind)
        scene.strand(kind, list(candidate), label=candidate.name)
    return scene


def pcr_products(template):
    first = PrimerExtension(template, pe1(), len(PE1_TAIL), PRIMER_SCOPE)
    second = PrimerExtension(first.product("PE1-initiated PCR daughter"), pe2(), 18, PRIMER_SCOPE)
    return first, second


def compatible_library(kind, template=None):
    if template is None:
        template = candidate_rt_product(kind)
    _, second = pcr_products(template)
    p5_daughter = second.product("PE2-initiated PCR daughter")
    complete = PrimerExtension(p5_daughter, pe1(), len(PE1_TAIL), PRIMER_SCOPE)
    read1_arm = PE2 + PE2_N6_ARM.top[18:]
    spacer = read1_arm[len(il.P5):-len(CUSTOM_READ1)]
    p5_side = [
        Segment("P5", il.P5, "p5"), Segment("PE2 linker", spacer, inferred=True),
        Segment("Custom Read 1 arm", CUSTOM_READ1, "r1", inferred=True),
    ]
    insert_parts = list(template)[1:-1]
    copied_insert = [
        Segment(part.name, complementary.top, part.tag, part.placeholder, part.inferred,
                feature=part.feature, length_bp=part.length_bp)
        for part, complementary in zip(reversed(insert_parts), complement_segments(insert_parts), strict=True)
    ]
    product = Construct([
        *list(pe1())[:2], Segment("Custom Read 2 arm", CUSTOM_READ2, "r2", inferred=True),
        *copied_insert, *complement_segments(p5_side),
    ], name=kind + " compatible library")
    reverse = Construct(complement_segments(list(p5_daughter)))
    if not all(PrimerExtension.matches_reference(copy, product) for copy in (reverse, complete.product())):
        raise ValueError("Reciprocal PE1 and PE2 must preserve the indexed library.")
    return product


def library_scene(template):
    scene = Scene()
    for kind, strand in template.strands.items():
        library = compatible_library(kind, Construct(strand.segs, name=strand.label))
        parts = list(library)
        opposite = complement_segments(parts)
        scene.strand(kind, parts, label=library.name)
        scene.anneal(kind + " complement", opposite, to=kind, pair=(opposite[-1].name, parts[0].name),
                     unpaired=tuple(part.name for part in opposite if part.is_role_token()),
                     label=kind + " complementary PCR daughter")
    return scene

def bead_primer_parts():
    return [
        Segment('Bead primer upstream regions', '[bead primer body]', placeholder=True),
        Segment('poly(dT) window', 'TTTTTT', note='Local repeat window; full tail length open'),
    ]


def barcode_views(*, copied=False, reporter=None):
    """Selected local contacts in the same droplet preparation."""
    view = Scene()
    for is_reporter, name, tail, copy in (
        (False, 'mRNA', 'poly(A)', 'RNA-derived cDNA'),
        (True, 'Antibody DNA tag', 'poly(dA)', 'Antibody-tag DNA copy'),
    ):
        if reporter is not None and reporter != is_reporter:
            continue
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
    oligos = g.input('antibody_azide_oligos', '5′-azide DNA tags with Table S1 Ab barcodes', K.OLIGO,
                     state=antibody_tag())
    click = g.input('antibody_click_condition', 'Source copper-free conjugation conditions', K.CONDITION)
    linked = g.product('linked_antibodies', 'Antibody–DNA conjugation reaction products', K.MOLECULAR)
    g.react('attach_antibody_dna', 'Couple the azide DNA tags to the modified antibodies',
            S.CHEMICAL_CONVERSION,
            ((cleared,R.TEMPLATE),(oligos,R.STRUCTURAL),(click,R.CONDITION)), (linked,))
    conjugates = g.product('antibody_tags', 'Recovered DNA-conjugated antibodies',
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
            (assay_mix,), geometry=StrandPCRGeometry(
                qc.state, tuple(PCRStrandContact(kind, analytical[-2][0].id, p1.state, len(PE1_TAIL))
                                for kind in qc.state.strands), PRIMER_SCOPE))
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
    amplified = g.product(prefix + "_amplified", prefix + " compatible indexed library",
                          K.MOLECULAR, state=library_scene(reserve.state))
    g.react(prefix+'_pcr','Amplify '+prefix+' branch with PE1/PE2',S.PCR,
        ((reserve,R.TEMPLATE),*production,(cycles,R.CONDITION),(program,R.CONDITION)),(amplified,),
        geometry=StrandPCRGeometry(
            reserve.state, tuple(PCRStrandContact(kind, production[-2][0].id, p1.state, len(PE1_TAIL))
                                 for kind in reserve.state.strands), PRIMER_SCOPE))
    representative = next(iter(reserve.state.strands.values()))
    _, pe2_contact = pcr_products(Construct(representative.segs, name=representative.label))
    g.annotate(DetailView(reserve.id, prefix + " compatible PE2 footprint on the PE1 daughter",
                          PRIMER_SCOPE, state=pe2_contact.rows()))
    ratio='0.7× AMPure XP' if prefix=='rna' else '1.2× AMPure XP'
    selection=g.input(prefix+'_final_beads',ratio,K.SELECTION)
    lib=g.product(prefix+'_library',prefix+' QuRIE-seq library',K.LIBRARY, state=amplified.state)
    waste=g.product(prefix+'_final_waste','Unretained '+prefix+' PCR/cleanup material',K.WASTE)
    g.react(prefix+'_final_cleanup','Purify '+prefix+' library',S.CLEANUP,
            ((amplified,R.TEMPLATE),(selection,R.SELECTION)),(lib,waste))
    g.discard(waste,'Removed with final library bead cleanup')
    assay=g.product(prefix+'_final_qc','Analytical material for Qubit/BioAnalyzer; amounts unassigned',K.QC)
    retained_lib=g.product(prefix+'_retained_library','Library retained after analytical QC selection',K.LIBRARY,
                           state=lib.state)
    g.react(prefix+'_qc_split','Reserve final-library analytical material',S.SPLIT,((lib,R.TEMPLATE),),(assay,retained_lib),changes_molecule=False)
    g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source final Qubit and BioAnalyzer characterization; aliquot sizes and detailed assay reactions outside this preparation model.'))
    contribution=g.product(prefix+'_pool_contribution','Selected '+prefix+' contribution for source joint sequencing pool',K.LIBRARY,
                           state=retained_lib.state)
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
    bead=g.input('bead_primers','Purchased 1CellBio primer-loaded gel beads (1CellBio does not publish the bead primer order)',K.MOLECULAR)
    rt,dtt,rnaseout,rt_buffer=_inventory(g,'superscript','Actual sourceRTinlet mixture:1.3xRTpremix/MgCl2/DTT/RNaseOUT/SuperScriptIII/water',(
        ('enzyme','SuperScriptIII component of sourceRTinlet supply',K.CATALYST),
        ('dtt','DTT component of same sourceRTsupply',K.MOLECULAR),
        ('rnaseout','RNaseOUT component of same sourceRTsupply',K.CATALYST),
        ('buffer','RT premix, MgCl2 and buffer of the same supply; premix formulation not printed',K.CONDITION)))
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
    exo_condition=g.input('exo_condition','Exonuclease I in FastDigest buffer, 37 °C for 30 min',K.CONDITION)
    exo=_one(g,'exo','Treat the recovered material with Exonuclease I',S.DIGESTION,recovered,'Exonuclease I',R.CATALYST,
             extra=((exo_condition,R.CONDITION),))
    fractionator=g.input('fractionator','0.6× AMPure XP size separation',K.SELECTION)
    rna=g.product('rna_fraction','Long RNA-derived material retained on beads',K.MOLECULAR,
                  state=barcode_views(copied=True, reporter=False))
    protein=g.product('protein_fraction','Short antibody-derived material retained in supernatant',K.MOLECULAR,
                      state=barcode_views(copied=True, reporter=True))
    g.react('fractionate','Retain both RNA and protein size fractions',S.SPLIT,
            ((exo,R.TEMPLATE),(fractionator,R.SELECTION)),(rna,protein))
    p1=g.input('pe1','PE1 with six-base sample/library index',K.OLIGO,state=pe1())
    p2=g.input('pe2','PE2 primer',K.OLIGO,state=pe2())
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
    random=g.input('pe2_n6','PE2-N6 random-hexamer RT primer',K.OLIGO,state=random_primer())
    prime=g.input('primescript_enzyme','Actual separate PrimeScriptRTenzyme supply; allocationviews for two branch RTreactions',K.CATALYST)
    prime_nt=g.input('primescript_nt','Separate dNTP supply for each RT',K.MOLECULAR)
    prime_buffer=g.input('primescript_buffer','Actual separate5xPrimeScriptbuffer stock,4uL perRT',K.CONDITION)
    prime_rnase=g.input('primescript_rnaseout','Actual separate RNaseOUTstock,1uL perRT',K.CATALYST)
    preheat_source = 'Published QuRIE-seq STAR Methods, mRNA and Protein libraries preparation'
    preheat = g.input('primescript_preheat', 'Primer setup: 1 µL of 10 nM each dNTP (as printed), 70 °C for 3 minutes, then ice',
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
                       state=rt_product('rna'))
    g.react('rna_rt','INFERRED — the fixed PE2 arm precedes the random tract and copied cDNA',S.REVERSE_TRANSCRIPTION,
        ((rna_priming,R.TEMPLATE),(rna_heated_primer,R.STRUCTURAL),(prime,R.CATALYST),(rna_heated_nt,R.STRUCTURAL),(prime_buffer,R.CONDITION),(prime_rnase,R.CATALYST)),(rna_cdna,))
    rna_rt_clean=_cleanup(g,'rna_rt_cleanup',rna_cdna,'1.2× AMPure XP')
    rna_contribution=_branch_finish(g,'rna',rna_rt_clean,p1,p2)
    prot_t7,prot_nt,prot_buf=_inventory(g,'protein_ivt_reagent','Actual60uL proteinbranchHiScribeT7IVTmixture',(
        ('enzyme','Source10xdilutedT7RNApolymerasemix',K.CATALYST),('nt','SourceexplicitATP/CTP/GTP/UTP10mM each; prose saysdNTP, sugar-class wording conflict preserved',K.MOLECULAR),('buffer','Source1xIVTreactionbuffer',K.CONDITION)))
    protein_ivt=g.product('protein_ivt_product','Amplified reporter RNA; promoter duplex handoff unresolved',
                          K.MOLECULAR)
    g.react('protein_ivt','Proteinbranch T7IVT50C15h as published',S.TRANSCRIPTION,((protein,R.TEMPLATE),(prot_t7,R.CATALYST),(prot_nt,R.STRUCTURAL),(prot_buf,R.CONDITION)),(protein_ivt,))
    protein_clean=_cleanup(g,'protein_ivt_cleanup',protein_ivt,'1.5× AMPure XP; elute20µL')
    backup=g.product('protein_backup','10µL post-IVT protein backup at−80°C',K.MOLECULAR)
    protein_rt_input=g.product('protein_rt_input','10µL post-IVT protein material for RT',K.MOLECULAR)
    g.react('protein_backup_split','Retain post-IVT protein backup',S.SPLIT,
            ((protein_clean,R.TEMPLATE),),(backup,protein_rt_input))
    g.mark_terminal(Terminal(backup.id,Disposition.STORED,'Source explicitly stores half of the20µL eluate at−80°C'))
    specific = g.input('protein_rt_primers', 'PE2-NNNN-Next1 and PE2-NNNN-BioHash2',
                       K.OLIGO, state=reporter_primer_mix(), inferred=True, source=REPORTER_REFERENCE)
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
    protein_cdna = g.product('protein_cdna', 'Compatible cDNA from the sequence-primed reporters',
                             K.MOLECULAR, state=rt_product('protein'))
    g.react('protein_rt','Protein-branch sequence-specific RT',S.REVERSE_TRANSCRIPTION,
            ((protein_priming,R.TEMPLATE),(protein_heated_primer,R.STRUCTURAL),(prime,R.CATALYST),(protein_heated_nt,R.STRUCTURAL),(prime_buffer,R.CONDITION),(prime_rnase,R.CATALYST)),(protein_cdna,))
    protein_rt_clean=_cleanup(g,'protein_rt_cleanup',protein_cdna,'1.5× AMPure XP')
    protein_contribution=_branch_finish(g,'protein',protein_rt_clean,p1,p2)
    pooled = g.product('pooled', 'Distinct RNA and reporter libraries in the joint sequencing pool',
                       K.LIBRARY, state=(*rna_contribution.state.rows(), *protein_contribution.state.rows()))
    g.react('pool','Pool source RNA/protein library contributions without concatenation',S.POOL,((rna_contribution,R.TEMPLATE),(protein_contribution,R.TEMPLATE)),(pooled,),changes_molecule=False)
    loading=g.product('loading_aliquot','Selected sequencing loading aliquot; amount unassigned',K.LIBRARY, state=pooled.state)
    remainder=g.product('pool_remainder','Untransferred sequencing pool stock; amount unassigned',K.LIBRARY)
    g.react('select_loading','Select joint sequencing loading aliquot',S.SPLIT,((pooled,R.TEMPLATE),),(loading,remainder),changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Sequencing does not imply consumption of the entire library pool.'))
    g.sequence(loading, SequencingPlan(
        library=compatible_library("rna"), primers=PRIMERS,
        acquired_roles=("Read 1", "Read 2"), unassigned_roles=("Index 1 (i7)",),
        read_uses={"Read 1": "include", "Read 2": "extract"},
        limitation="The two library classes were pooled as separate molecules for the NextSeq 500. "
                   "Both examples have compatible printed Read 1 and Read 2 contacts. The custom "
                   "Index 1 contact shows the six-base PE1 slot. Acquired index cycles, the exact "
                   "index member and broader native bead sequence remain open."))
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
        'exo_reagent','exo_condition','exo_product','exo','fractionator','rna_fraction','protein_fraction','fractionate','pe1','pe2',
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
        model_choice='Draw six Ns (inferred): the PE2-N6 name, the 38-bp length (32-base arm + 6) and the Methods random hexamer agree.',
        evidence='Original rendered table inspected; this is not a text-extraction-only discrepancy.',
        uncertainty='The five printed Ns appear to be a table typo; the manufactured order itself is not printed elsewhere.',slot=AnnotationSlot.BEFORE_WORKFLOW))
    return g.require_publishable()

def _open_route(graph, source_label, source_state, transitions):
    route = Workflow(MolecularState(source_label, tuple(source_state.rows())), track_graph=False)
    for endpoint, label, note in transitions:
        output = graph.materials[endpoint]
        if output.state is None:
            state = Scene()
            state.strand("precursor", [role(output.label)])
        else:
            state = output.state
        route.react(label, state.rows(), name=output.label, note=note)
    return workflow_panel(route, cls="long")


def render_page():
    from protocol_views import OligoEntry, OligoSection, SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph()
    shared_start = graph.materials["barcode_primed_mix"].state
    reporter_library = compatible_library("Next1")
    reporter = sp.diagram(
        reporter_library, PRIMERS, caption="Inferred reporter library with the Next1 RT reference",
        short_labels=True, label_segments=True, role_labels={"Index 1 (i7)": "Index 1 (i7) (candidate)"},
    )
    starts = graph.materials["rna_fraction"].state
    reporter_start = graph.materials["protein_fraction"].state

    return assemble_page(graph, [
        head("QuRIE-seq — intracellular protein and RNA"),
        '<div class="wrap" data-protocol-complete="true"><h1>QuRIE-seq</h1>',
        '<p>The selected BJAB preparation captures endogenous RNA and DNA-tagged '
        'antibody reporters in the same droplet. Size selection separates the branches '
        'for amplification before the distinct libraries are pooled for sequencing.</p>',
        info('<a href="https://doi.org/10.1016/j.crmeth.2021.100070">'
             'Published STAR Methods and Supplementary Table S3</a>.'),
        '<h2>Shared droplet barcoding</h2>',
        _open_route(graph, "Released bead priming contacts", shared_start, (
            ("barcoded_mix", "Copy mRNA and antibody tags with a shared bead barcode",
             "The bead primer’s poly(dT) pairs with the poly(A) RNA or poly(dA) reporter. The "
             "two copies remain independent molecules."),
            ("rna_fraction", "Recover the barcoded copies and separate them by size",
             "After emulsion break, recovery and ExoI treatment, 0.6× AMPure retains RNA-derived "
             "copies on the beads. Short antibody-tag copies stay in the supernatant."),
        )),
        '<h2>RNA library</h2>',
        _open_route(graph, "Long bead-bound fraction", starts, (
            ("rna_ivt_product", "Copy the second DNA strand and amplify by T7 transcription",
             "Second-strand synthesis precedes the reported RNA-branch IVT. 1CellBio does not "
             "publish the bead primer or its T7 promoter order."),
            ("rna_cdna", "Fragment the amplified RNA and reverse transcribe with PE2-N6",
             "The first strand retains the fixed arm. The Methods describe a random hexamer. "
             "Table S3 names it N6 with a 38-base length but prints five Ns; six are drawn."),
            ("rna_pool_contribution", "Add PE1 and PE2 library ends",
             "PE1 supplies P7 and the six-base index. Its inferred copied partner allows PE2 to "
             "add P5 and complete the compatible Read 1 arm. Cleanup retains the indexed DNA."),
        )),
        '<h2>Antibody-reporter library</h2>',
        _open_route(graph, "Short supernatant fraction", reporter_start, (
            ("protein_ivt_product", "Amplify the reporter material by T7 transcription",
             "The study reports reporter IVT after size separation. Its promoter duplex and how "
             "it forms remain unresolved."),
            ("protein_cdna", "Copy the reporter RNA with the named Next1 and BioHash2 primers",
             "The final Methods name both primers. Their v1 reference orders show a fixed PE2 arm "
             "and four random bases. The native reporter binding register remains open."),
            ("protein_pool_contribution", "Add the indexed PE1 and PE2 ends to the reporter copies",
             "Both reporter references have the same fixed PE2 arm. The modeled amplification "
             "retains both outer arms and the reporter body while leaving the raw tag coordinate open."),
        )),
        '<details><summary>Full droplet preparation, library branches and QC</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Primer orders and related source differences</summary>',
        AnnotationSlot.BEFORE_WORKFLOW,
        OligoSection("Published primer orders and scoped reporter references", (
            OligoEntry("PE1 index pattern", tuple(pe1())),
            OligoEntry("PE2", tuple(pe2())),
            OligoEntry("PE2-N6 (N6 inferred; Table S3 prints five Ns)", tuple(random_primer())),
            *(OligoEntry(kind + " bioRxiv v1 named order", tuple(reporter_primer(kind))) for kind in REPORTER_ARMS),
            *(OligoEntry(primer.name, (Segment(primer.name, primer.seq),)) for primer in PRIMERS),
        ), note_html="The final methods specify PE1 and PE2 for both branches. The final table "
                     "omits the two named reporter RT orders. The v1 references support the pictured "
                     "fixed arms without assigning a native tag register."),
        '<p>Table S1 lists the 8-base antibody identifiers, including Histone H3 '
        '<code>CAATCCCT</code>. Their exact coordinates and orientation in the raw reporter read '
        'remain open.</p>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<p>The RNA and reporter IVT temperatures are 37 °C and 50 °C respectively. '
        'The protein IVT paragraph lists ribonucleotides while calling the supply dNTPs. The '
        'model follows the listed ATP, CTP, GTP and UTP. The printed RT dNTP concentration remains open.</p>',
        '</details>',
        SequencingReadout(
            "loading_aliquot", caption="Inferred RNA library with the printed PE1 and PE2 ends",
            note="The three compatible custom-primer contacts use the final Table S3 orders. "
                 "The Read 2 and Index primers face opposite ways across the same duplex interval.",
            reads=(
                SourceRead("Read 1", None, "Transcript sequence or the antibody reporter. The reporter "
                           "record describes a 35-base stored read and an 8-base processed tag.", "include"),
                SourceRead("Read 2", None, "Two cell barcode parts, an intervening adapter and a UMI. "
                           "The matched records describe a 51-base stored read.", "extract"),
            ),
            after_html=reporter + '<p>The BioHash2 reference has the same outer arms. The reporter '
                       'register, exact library index member and Index 1 acquisition remain open.</p>',
        ),
        '<p><a href="01_qurie_seq.html">Research notes</a></p>',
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
    c('PE2-N6 random tract is an inferred hexamer',(list(random_primer())[-1].inferred,len(list(random_primer())[-1].top)),(True,6))
    c('DTT reduction follows physical encapsulation',g._producer[g.steps['reduce'].inputs[0].material],'partition')
    c('protein backup cannot be pooled',g._consumers['protein_backup'],[])
    c('pool combines actual separate branch contributions',[p.material for p in g.steps['pool'].inputs],['rna_pool_contribution','protein_pool_contribution'])
    c('same actual RTstock supplies components',[p.material for p in g.steps['superscript_components'].inputs],['superscript'])
    c('IVT consumes explicit source ribonucleotide inventories',[any(p.material==b+'_ivt_reagent_nt' and p.role is R.STRUCTURAL for p in g.steps[b+'_ivt'].inputs) for b in ('rna','protein')],[True,True])
    c('untransferred joint pool survives loading',g.terminals['pool_remainder'].disposition,Disposition.UNRESOLVED)
    reporter_source = f.parent / "2020.12.02.408120_media-1.pdf.txt"
    if reporter_source.exists():
        body = "".join(reporter_source.read_text().split())
        for kind in REPORTER_ARMS:
            order = "".join(part.top for part in reporter_primer(kind))
            c(f"v1 Table S3 transcribes the full {kind} reference", (len(order), order in body), (52, True))
    else:
        c.skip("Named reporter primer orders", "External bioRxiv v1 supplement unavailable")
    c("Source custom Index and Read 2 share opposite strands of one duplex",
      (revcomp(CUSTOM_READ2), CUSTOM_READ2[:len(PE1_TAIL)]), (CUSTOM_INDEX, PE1_TAIL))
    for branch in ("rna", "protein"):
        amplified = g.materials[branch + "_amplified"].state
        recovered = g.materials[branch + "_pool_contribution"].state
        c(f"{branch} pooled library retains the PCR duplexes", recovered is amplified, True)
        template = g.materials[branch + "_pcr_input"].state
        for kind, strand in template.strands.items():
            first, second = pcr_products(Construct(strand.segs, name=strand.label))
            c(f"{kind} reciprocal PCR proves the 16- and 18-base primer landings",
              (first.anneal_nt, second.anneal_nt), (16, 18))
            modeled = Construct(amplified.strands[kind].segs)
            c(f"{kind} carries the exact compatible Read 1, Index 1 and Read 2 contacts",
              tuple(sp.locate(modeled, primer).free5 for primer in PRIMERS), (0, 0, 0))
    plan = g.sequencing["loading_aliquot"]
    c("Labeled index contact leaves acquisition open",
      (tuple(plan.read_lengths), plan.unassigned_roles), ((), ("Index 1 (i7)",)))
    from presentation_audit import sequencing_end_problems
    c("Both compatible library views match a visible production end",
      sequencing_end_problems(render_page()), [])
    c.report(exit_on_fail=True)
