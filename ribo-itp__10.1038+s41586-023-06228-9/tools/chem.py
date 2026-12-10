"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState, Scene, Segment, Workflow, feature, revcomp
from protocol_graph import (DepositedReadLayout, Disposition, Highlight, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan, SourceItem,
                            StepKind as S, Terminal)
from pcr import PCRGeometry

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label,*,library=False):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',K.LIBRARY if library else K.MOLECULAR,state=x.state)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source mixture',catalyst=False,product=None,state=None,chemical_state=None,molecular=False):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else (K.MOLECULAR if molecular else K.CONDITION))
    y=g.product(key+'_product',product or label+'; all physical reaction companions retained until separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
    kwargs={}
    if kind==S.MAGIC:kwargs['reason']='Source operation established; exact internal chemistry/geometry not assembled from unreviewed historical originals.'
    inputs=[(x,R.TEMPLATE),(stock,R.CATALYST if catalyst else (R.STRUCTURAL if molecular else R.CONDITION))]
    if molecular:
        env=g.input(key+'_environment','Source reaction/workup environment; molecular reagent is a separate physical contribution',K.CONDITION);inputs.append((env,R.CONDITION))
    if kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING} and not catalyst:
        enzyme=g.input(key+'_enzyme','Explicit catalytic component of source mixture: '+reagent,K.CATALYST);inputs.append((enzyme,R.CATALYST))
    g.react(key,label,kind,inputs,(y,),**kwargs);return y

def qc_split(g,key,x,label):
    assay=g.product(key+'_assay','Physically separate source analytical aliquot',K.QC)
    kept=g.product(key+'_retained','Unassayed retained preparation for downstream library work',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
SOURCE='Published PMC10307641 overview70–90/Methods188–248/processing256–258; sourceoligooriginalMOESM9 (mainTableS7, workbookheaderTable5); reporting-summaryMOESM2 selectedidentity. DOI10.1038/s41586-023-06228-9.'
MARKERS=(('/5ATTO488N/CTGCTGGAGTTCGTGACC/3ddC/','CTGCTGGAGTTCGTGACC'),('/5ATTO488N/CCTCCTTGTATAAATCCTGGTTGCTGTCTCTTTAT/3ddC/','CCTCCTTGTATAAATCCTGGTTGCTGTCTCTTTAT'))
@dataclass(frozen=True)
class BlockedMarkerDNA:
    body:str
    terminal_base:str='C'
    terminal_sugar:str='2prime3prime-dideoxyribose'
    fluorophore:str='ATTO488N'
    def __post_init__(self):
        if not self.body or set(self.body)-set('ACGT') or self.terminal_base!='C' or self.terminal_sugar!='2prime3prime-dideoxyribose' or self.fluorophore!='ATTO488N':raise ValueError('Explicit sourceATTO-DNAterminalddCnucleotide required')
    @property
    def sequence(self):return self.body+self.terminal_base
    def extend_at_three_oh(self,new_dna):raise ValueError('Source terminalddC lacks3OH required by this selected extension relation; no universal amplification prediction')
    def scene(self,name):
        sc=Scene();sc.strand(name,[Segment(name+'_body',self.body),Segment(name+'_ddc',self.terminal_base,note='Actual terminalddC nucleotide; base retained with2prime3prime-dideoxyribose')],mod5=self.fluorophore,mod3='ddC (no3primeOH)',label='Sourcefluorescent marker, notsampleUMI');return sc
@dataclass(frozen=True)
class SelectedRPF:
    sequence:str
    three_end:str='phosphate'
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGU') or self.three_end not in {'phosphate','OH'}:raise ValueError('ExplicitselectedRNA/3end classrequired, populationenddistributionnotpredicted')
    def dephosphorylate(self):return SelectedRPF(self.sequence,'OH')
    def tail(self,adenylates):
        if self.three_end!='OH' or type(adenylates)!=int or adenylates<1:raise ValueError('SelectedpolyAtailingrequires3OH andcallerassignedpositivetail length')
        return SelectedRPF(self.sequence+'A'*adenylates,'OH')

def umi_inventory():
    sc=Scene();sc.strand('umi_adapter',[Segment('umi','N'*12,placeholder=True,feature=feature('riboitp.umi','umi','unknown',note='Source12nt readUMI; physicalkitoligoflanks/orderunassembled')),Segment('unknown_flank','[sourcekitadapterflanks/endgeometryunassembled]',placeholder=True)],label='UMI component inventory only; not an assembledsourceoligo orcomplete read');return sc

def tailed_footprint():
    sc = Scene()
    sc.strand("tailed RNA", [
        Segment("RPF body", "X" * 12, placeholder=True),
        Segment("poly(A) after tailing", "A" * 8, inferred=True),
    ], label="INFERRED — representative tailed RNA", mod3="OH")
    sc.note("tailed RNA", "The poly(A) window illustrates tail chemistry. Its width is not a measured tail length.")
    sc.strand("companion material", [
        Segment("other RNA and marker DNA", "[untailed RNA, blocked DNA markers and reaction material]", placeholder=True)
    ])
    return sc


def converted_footprint():
    sc = tailed_footprint()
    rpf, tail = sc.strands["tailed RNA"].segs
    sc.anneal("first cDNA", [
        Segment("D-Plex RT-primer-derived region", "X" * 8, placeholder=True, inferred=True),
        Segment("dT across the tail window", revcomp(tail.top), inferred=True),
        Segment("footprint copy", "x" * len(rpf), placeholder=True, inferred=True),
        Segment("D-Plex TSO-derived region", "X" * 8, placeholder=True, inferred=True),
    ], to="tailed RNA", pair=("dT across the tail window", tail.name),
       label="INFERRED — regional cDNA after template switching")
    sc.note("first cDNA", "Representative pairing window. Native primer boundaries, tail length "
                         "and template-switch junction remain open.")
    return sc


def amplified_footprint(template, *, show_read_regions=False):
    converted = template.strands['first cDNA']
    regions = converted.segs
    if show_read_regions:
        # The guide's Read 1 direction is opposite to the first-copy orientation.
        regions = [*regions[:-1],
                   Segment('Complement of the four RT-derived read bases', 'N' * 4,
                           placeholder=True, inferred=True),
                   Segment('Complement of the 12-base read UMI', 'N' * 12,
                           placeholder=True, inferred=True,
                           feature=feature('riboitp.umi', 'umi', 'unknown')),
                   Segment('Unassigned Read 1-side flank', 'XXXX',
                           placeholder=True, inferred=True)]
    sc = Scene.duplex(regions, label='INFERRED — duplex carrying the selected footprint copy')
    sc.note('top', 'The poly(A)-derived interval and footprint remain together. '
                   'Native primer contacts and exact index boundaries remain open.')
    if show_read_regions:
        sc.note('bottom', 'In the later guide, Read 1 enters from the UMI end, then crosses '
                          'the RT-derived bases, the footprint and the tail.')
    return sc


def graph_for_mode(mode='single_cell_mnase'):
    if mode not in {'single_cell_mnase','single_cell_rnasei','100_cell_mnase','mouse_mnase_single','mouse_mnase_udi'}:raise ValueError('Selectedsource sample/nuclease/indexbranch required')
    rnasei=mode=='single_cell_rnasei';mouse=mode.startswith('mouse');single_index=mode in {'100_cell_mnase','mouse_mnase_single'}
    selected_human_mnase = mode == 'single_cell_mnase'
    dual_index = selected_human_mnase or mode == 'mouse_mnase_udi'
    human_mnase_source = 'Author GEO submission GSM7182544 (K562 single-cell replicate 5), SRX20001809'

    g=ProtocolGraph('Ribo-ITP — '+mode,authority=SOURCE,representation='published_instance')
    x=g.input('cells','Source100K562cells' if mode=='100_cell_mnase' else ('Sourcemouseoocyte/embryo collectedindividually' if mouse else ('Single K562 cell, MNase replicate GSM7182544' if selected_human_mnase else 'SourcesingletDAPInegativeK562cellFACScollection')),K.MOLECULAR,primary=True)
    x = op(g, 'lyse', x, 'Lyse in the Ribo-ITP working buffer',
           S.EXTRACTION, reagent='MOESM8 working lysis buffer: BisTris pH 7.2, Triton X-100, '
                                'MgCl₂, CaCl₂, NaCl, cycloheximide and DTT')
    g.declare_reviewed_scope(('lyse_reagent', 'lyse'),
                             'Published Ribo-ITP Methods and Supplementary Table 6, '
                             'MOESM8 Sheet1, Lysis buffer – working solution')
    x=op(g,'digest',x,'SourceRNaseI1:300stock37C15min' if rnasei else 'SourceMNase37C30min; dilutionselectedbysamplemode',S.DIGESTION,reagent='SourceRNaseIAmbion' if rnasei else 'SourceMNaseNEB',catalyst=True,product='Nuclease-digestedcellularlysate containingRPFs/otherRNA/DNA/protein/debris; exactfragmentends/uniformprotectionnotasserted')
    x=op(g,'quench',x,'Source0.1%SDSstopRNaseI' if rnasei else 'Source10mMEGTAstopMNase',S.QUENCHING,reagent='SourceSDS' if rnasei else 'SourceEGTA',molecular=True)
    capture_source = 'Published Ribo-ITP Methods, sample preparation and nuclease digestion'
    if selected_human_mnase:
        capture_source += '; ' + human_mnase_source
    g.declare_reviewed_scope(('cells', 'digest', 'digest_reagent', 'quench', 'quench_reagent',
                              'quench_environment'), capture_source)
    inputs=[(x,R.TEMPLATE)]
    for i,(written,body) in enumerate(MARKERS):
        m=BlockedMarkerDNA(body);a=g.input('marker_'+str(i),'SourcefluorescentDNAmarker '+written,K.OLIGO,state=m.scene('marker_'+str(i)),chemical_state=m);inputs.append((a,R.SPIKE_IN))
    xmix=g.product('lysate_markers','Actualdigestedlysate plusblockedfluorescentDNAmarkers',K.MOLECULAR)
    g.react('add_markers', 'Add separate fluorescent mobility markers before ITP',
            S.GENERIC, inputs, (xmix,), changes_molecule=False,
            source='Published Methods, On-chip RPF extraction using ITP, and '
                   'Supplementary Fig. 1 source-data lane descriptions.')
    g.declare_reviewed_scope(('marker_0', 'marker_1', 'add_markers'),
                             'Published Methods, Supplementary Table 7 and '
                             'Supplementary Fig. 1 source-data lane descriptions.')
    channel_source = ('Published Methods, On-chip RPF extraction using ITP; '
                      'online Ribo-ITP v1 §4.9 and Supplementary Table 6')
    apparatus = g.input('itp_chip', 'PDMS chip with 5% and 10% polyacrylamide, '
                        'leading and trailing electrolytes, and initial running buffer', K.CONDITION)
    paused = g.product('itp_paused', 'Chip preparation paused at the leading edge '
                       'of the shorter marker', K.MOLECULAR)
    g.react('itp_migrate', 'Run the marked sample to the first collection boundary', S.GENERIC,
            ((xmix, R.TEMPLATE), (apparatus, R.CONDITION)), (paused,),
            changes_molecule=False, source=channel_source)
    wash_water = g.input('elution_wash_water', 'Two nuclease-free water washes', K.CONDITION)
    washed = g.product('itp_washed', 'Retained channel material after the elution well is washed',
                       K.MOLECULAR)
    early_well = g.product('itp_early_well', 'Removed running buffer and wash liquid '
                           'from the elution well', K.WASTE)
    g.react('wash_elution_well', 'Discard the initial well buffer and wash the well',
            S.CLEANUP, ((paused, R.TEMPLATE), (wash_water, R.CONDITION)),
            (washed, early_well), source=channel_source)
    g.discard(early_well, 'The well liquid is discarded before the collection run.')
    collection = g.input('itp_collection_buffer', 'Collection medium, 8:2 nuclease-free '
                         'water and D-Plex Dephosphorylation Buffer', K.SELECTION)
    kept = g.product('itp_eluate', 'Collected between-marker RPF-enriched eluate; '
                     'carryover remains possible', K.MOLECULAR)
    other = g.product('itp_other', 'Retained channel and reservoir material outside the '
                      'collected fraction; exact composition and fate open', K.MOLECULAR)
    collection_source = (channel_source + '; Supplementary Figure 1 (MOESM1), '
                         'Fig. 2b source lanes illustrating the marker-flanked collection')
    g.react('itp', 'Refill the well and collect until the longer marker begins to enter',
            S.SELECTION, ((washed, R.TEMPLATE), (collection, R.SELECTION)), (kept, other),
            source=collection_source)
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                             'Outside the collected eluate; later fate unassigned.'))
    g.declare_reviewed_scope(('itp_chip', 'itp_migrate', 'elution_wash_water', 'wash_elution_well',
                              'itp_collection_buffer', 'itp'), collection_source)
    library_source = 'Published Methods, library preparation; online Ribo-ITP v1 §4.10'
    dr = g.input('dephosphorylation_kit_reagent', 'D-Plex Dephosphorylation Reagent',
                 K.MOLECULAR)
    pnk = g.input('dephosphorylate_reagent', 'Added T4 polynucleotide kinase', K.CATALYST)
    programme = g.input('dephosphorylation_conditions', 'Source kit reaction and extended incubation',
                        K.CONDITION)
    repaired_view = Scene()
    repaired_view.strand('selected RNA fragment', [
        Segment('End-repaired RNA footprint', '[variable footprint RNA]', placeholder=True)
    ], label='Selected RPF class with a 3′ hydroxyl', mod3='OH')
    repaired_view.strand('possible companions', [
        Segment('Other RNA and blocked marker DNA', '[other RNA and marker DNA]', placeholder=True)
    ], label='Separate possible co-carried molecules; terminal chemistry and recovery vary by class')
    x = g.product('dephosphorylate_product', 'Selected dephosphorylated RPF classes '
                  'with 3′ hydroxyls, plus possible companions', K.MOLECULAR, state=repaired_view)
    g.react('dephosphorylate', 'Dephosphorylate the collected RNA with the kit reagent and T4 PNK',
            S.DEPHOSPHORYLATION, ((kept, R.TEMPLATE), (dr, R.STRUCTURAL),
                                  (pnk, R.CATALYST), (programme, R.CONDITION)), (x,),
            source=library_source)
    x=op(g,'poly_a',x,'Polyadenylate selected RPF termini',S.TAILING,catalyst=True,
         reagent='D-Plex tailing reagent; historical kit formulation unassigned',
         state=tailed_footprint(),product='Representative tailed RPF with untailed RNA, markers and reaction companions')
    g.declare_reviewed_scope(('dephosphorylation_kit_reagent', 'dephosphorylate_reagent',
                              'dephosphorylation_conditions', 'dephosphorylate', 'poly_a',
                              'poly_a_reagent'),
                             library_source + '; published Fig. 2c and later D-Plex guide.')
    rt = g.input('rt_components', 'Actual D-Plex RT supplies; packaging and counts unassigned',
                 K.MOLECULAR, state=umi_inventory())
    rt_cat = g.product('rt_catalyst', 'Reverse transcriptase contribution', K.CATALYST)
    rt_nts = g.product('rt_nts', 'RT nucleotide substrates; exact doses unassigned', K.MOLECULAR)
    rt_primer = g.input('rt_primer', 'Separate RTPM stock specified for low-input RT; sequence unassigned',
                        K.OLIGO, source=library_source)
    tso = g.input('tso_stock', 'Separate template-switching oligo stock; exact order unassigned',
                  K.OLIGO, state=scene('Separate TSO stock', 'NNNNNNNN'),
                  source=library_source)
    rt_buffer = g.product('rt_buffer', 'RT buffer components; historical composition unresolved', K.CONDITION)
    g.react('rt_inventory', 'Identify the RT supply classes', S.GENERIC,
            ((rt, R.TEMPLATE),), (rt_cat, rt_nts, rt_buffer),
            changes_molecule=False)
    water = g.input('tso_water', 'Nuclease-free water for the 1:2 TSO dilution', K.CONDITION)
    diluted_tso = g.product('tso_diluted', 'Template-switching oligo after 1:2 dilution',
                            K.OLIGO, state=tso.state)
    g.react('dilute_tso', 'Dilute the template-switching oligo 1:2 before RT', S.GENERIC,
            ((tso, R.TEMPLATE), (water, R.CONDITION)), (diluted_tso,), changes_molecule=False)
    cdna=g.product('cdna_mix','SourcecDNApopulationwithUMIadapter plusoriginalRNA/markerDNA/unextendedprimers/remnants; fullTSO/primer/endgeometryunassembled',K.MOLECULAR,state=converted_footprint(),inferred=True)
    g.react('rt','INFERRED — reverse-transcribe and template-switch the tailed RNA',S.REVERSE_TRANSCRIPTION,((x,R.TEMPLATE),(rt_cat,R.CATALYST),(rt_nts,R.NUCLEOTIDES),(rt_primer,R.STRUCTURAL),(diluted_tso,R.STRUCTURAL),(rt_buffer,R.CONDITION)),(cdna,),source='Ribo-ITP Methods; D-Plex C05030001 v2 steps 2–3 as a later guide for the named kit')
    g.declare_reviewed_scope(('rt_components', 'rt_inventory', 'rt_primer', 'tso_stock', 'tso_water',
                              'dilute_tso', 'rt'),
                             library_source + '; Diagenode C05030001 SDS and later kit guide.')
    amplified_half = g.product('cdna_half', 'Selected half of the cDNA reaction',
                               K.MOLECULAR, state=cdna.state)
    saved = g.product('cdna_remainder', 'Backup half of the cDNA reaction',
                      K.MOLECULAR, state=cdna.state)
    g.react('halve_cdna', 'Reserve one cDNA aliquot as a backup', S.SPLIT,
            ((cdna, R.TEMPLATE),), (amplified_half, saved), source=library_source)
    g.mark_terminal(Terminal(saved.id, Disposition.STORED,
                             'The online protocol specifies frozen storage of the backup.'))
    pcr_water = g.input('cdna_replacement_water', 'Nuclease-free water replacing '
                        'the reserved aliquot volume', K.CONDITION)
    adjusted = g.product('cdna_for_pcr', 'Volume-adjusted selected cDNA aliquot',
                         K.MOLECULAR, state=amplified_half.state)
    g.react('replace_cdna_volume', 'Replace the reserved volume with water before PCR',
            S.GENERIC, ((amplified_half, R.TEMPLATE), (pcr_water, R.CONDITION)),
            (adjusted,), changes_molecule=False, source=library_source)
    g.declare_reviewed_scope(('halve_cdna', 'cdna_replacement_water', 'replace_cdna_volume'),
                             library_source)
    pcr_source = library_source + '; D-Plex guide v2 steps 4.1–4.2 comparator'
    if selected_human_mnase:
        pcr_source += '; ' + human_mnase_source
    master_mix = g.input('pcr_mix', 'D-Plex PCR Master Mix', K.MOLECULAR, source=pcr_source)
    polymerase = g.product('pcr_polymerase', 'Polymerase contribution in the master mix', K.CATALYST)
    nucleotides = g.product('pcr_nts', 'Nucleotide contribution in the master mix', K.MOLECULAR)
    buffer = g.product('pcr_buffer', 'Buffer contribution in the master mix', K.CONDITION)
    g.react('pcr_master_mix_roles', 'Identify the contributions from the D-Plex PCR master mix',
            S.GENERIC, ((master_mix, R.TEMPLATE),), (polymerase, nucleotides, buffer),
            changes_molecule=False, source=pcr_source)
    g.declare_reviewed_scope((master_mix.id, 'pcr_master_mix_roles'), pcr_source)
    if single_index:
        forward = g.input('pcr_primer_f', 'D-Plex single-index module forward primer contribution',
                          K.OLIGO, inferred=True, source=pcr_source)
        reverse = g.input('pcr_primer_r', 'D-Plex single-index module indexed reverse primer contribution',
                          K.OLIGO, inferred=True, source=pcr_source)
        g.declare_reviewed_scope((forward.id, reverse.id), pcr_source)
    else:
        primer_label = ('D-Plex paired unique dual-index primer preparation' if dual_index
                        else 'D-Plex PCR primer supply; selected module unassigned')
        primer_stock = g.input('pcr_primer_stock', primer_label,
                               K.MOLECULAR, inferred=not selected_human_mnase, source=pcr_source)
        forward = g.product('pcr_primer_f', 'Forward contribution to PCR', K.OLIGO)
        reverse = g.product('pcr_primer_r', 'Reverse contribution to PCR', K.OLIGO)
        g.react('pcr_primer_roles', 'Identify the two primer contributions',
                S.GENERIC, ((primer_stock, R.TEMPLATE),), (forward, reverse),
                changes_molecule=False, source=pcr_source)
        g.declare_reviewed_scope((primer_stock.id, 'pcr_primer_roles'), pcr_source)
    cycles = g.input('pcr_cycle_count', 'Source 17 PCR cycles', K.CONDITION,
                     source=library_source)
    x = g.product('pcr_product', 'Amplified DNA and unseparated reaction companions',
                  K.MOLECULAR, state=amplified_footprint(adjusted.state,
                                                       show_read_regions=selected_human_mnase))
    g.react('pcr', 'Amplify the selected cDNA aliquot for 17 cycles',
            S.PCR, ((adjusted, R.TEMPLATE), (forward, R.STRUCTURAL),
                    (reverse, R.STRUCTURAL), (polymerase, R.CATALYST),
                    (nucleotides, R.NUCLEOTIDES), (buffer, R.CONDITION), (cycles, R.CONDITION)), (x,),
            geometry=PCRGeometry.unavailable(
                adjusted.state, reason='The study cycles the adjusted cDNA input. The D-Plex guide '
                                       'supports stock roles, while the actual first-strand ends, selected '
                                       'primer members and occupied contacts remain unresolved.'),
            source=pcr_source)
    g.declare_reviewed_scope((cycles.id, 'pcr'), pcr_source)
    qc_source = 'Published Ribo-ITP Methods, Library preparation, PMC10307641 JATS line 248'
    aliquot = g.product('qc_library_sample', 'Library aliquot for Bioanalyzer dilution',
                        K.MOLECULAR, state=x.state)
    xkeep = g.product('production_library', 'Retained production library', K.LIBRARY, state=x.state)
    g.react('assay_split', 'Allocate an analytical sample from the amplified library', S.SPLIT,
            ((x, R.TEMPLATE),), (aliquot, xkeep), source=qc_source, changes_molecule=False)
    diluent = g.input('bioanalyzer_diluent', 'Analytical diluent; identity and stock volume unassigned',
                      K.CONDITION)
    diluted = g.product('qc_library_diluted', '1:4 dilution for Bioanalyzer assessment',
                        K.MOLECULAR, state=aliquot.state)
    g.react('bioanalyzer_dilution', 'Dilute only the analytical library sample', S.GENERIC,
            ((aliquot, R.TEMPLATE), (diluent, R.CONDITION)), (diluted,),
            changes_molecule=False, source=qc_source)
    assay = g.product('bioanalyzer_aliquot', 'High Sensitivity DNA Bioanalyzer assay sample',
                      K.QC, state=diluted.state)
    assay_supply = g.input('bioanalyzer_assay_supply', 'Agilent High Sensitivity DNA kit', K.CONDITION)
    estimate = g.product('target_peak_estimate', 'Target peak concentration estimate for pooling',
                         K.CONDITION)
    g.react('bioanalyzer_assay', 'Assess the diluted sample and estimate the target peak concentration',
            S.GENERIC, ((diluted, R.TEMPLATE), (assay_supply, R.CONDITION)), (assay, estimate),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'The measured sample remains on the analytical route.'))
    peer_state = Scene()
    peer_state.strand('other libraries', [
        Segment('other selected library molecules', '[other pool members]', placeholder=True),
    ])
    other_libraries = g.input('other_libraries', 'Other selected source libraries', K.MOLECULAR,
                              state=peer_state, source=qc_source)
    x = g.product('pooled_library', 'Pool of the retained production library and selected peers',
                  K.LIBRARY, state=(*xkeep.state.rows(), *other_libraries.state.rows()))
    g.react('pool', 'Pool production libraries using the measured peaks for approximately equimolar representation',
            S.POOL,
            ((xkeep, R.TEMPLATE), (other_libraries, R.TEMPLATE), (estimate, R.CONDITION)),
            (x,), source=qc_source)
    g.declare_reviewed_scope((
        'assay_split', 'bioanalyzer_diluent', 'bioanalyzer_dilution',
        'bioanalyzer_assay_supply', 'bioanalyzer_assay', 'other_libraries', 'pool',
    ), qc_source)
    x=clean(g,'ampure',x,'Source1.8xAMPureXPcleanup',library=True)
    g.declare_reviewed_scope(('ampure_condition', 'ampure'), library_source)
    if rnasei:selection='SourceRNaseIsingle-cell200bpproduct PAGEpurification'
    elif single_index:selection='SourceBluePippin3%dye-freeBDQ3010tight173–207bp window'
    elif dual_index:selection='BluePippin BDQ3010 dye-free 3% cassette, tight 183–217 bp window'
    else:selection='SourceBluePippinBDQ3010 sizeselection; single-cellhumanindexmodule/windowunassigned'
    if not rnasei:
        cassette_source = 'Sage Science BluePippin Operations Manual Rev H, §25.1, BDQ3010'
        selection += '; kit reference uses Q3 internal standards'
        if selected_human_mnase:
            cassette_source += '; ' + human_mnase_source
    else:
        cassette_source = 'Published Ribo-ITP Methods, RNase I-digested single-cell library preparation'
    selection_reagent = g.input('size_select_condition', selection, K.SELECTION, source=cassette_source)
    selected = g.product('size_select_kept', 'Recovered library in the selected size interval',
                         K.LIBRARY,state=x.state)
    excluded = g.product('size_select_waste', 'Material outside the collected size interval', K.WASTE)
    g.react('size_select', selection, S.SELECTION,
            ((x,R.TEMPLATE),(selection_reagent,R.SELECTION)), (selected,excluded),
            changes_molecule=False,source=cassette_source)
    g.discard(excluded, 'Outside the collected size-selected library; exact compositions remain open.')
    g.declare_reviewed_scope(('size_select','size_select_condition'),cassette_source)
    if mode == '100_cell_mnase':
        recovery_qc_source = 'Cenik lab Ribo-ITP protocol, §4.10 item 7'
        retained = g.product('selected_library_stock', 'Recovered production library',
                             K.LIBRARY, state=selected.state)
        aliquot = g.product('selected_library_qc', 'Analytical sample from the recovered library',
                            K.QC, state=selected.state)
        g.react('allocate_recovery_qc', 'Allocate an aliquot from the BluePippin eluate',
                S.SPLIT, ((selected, R.TEMPLATE),), (retained, aliquot),
                changes_molecule=False, source=recovery_qc_source)
        device_qc = g.input('recovery_bioanalyzer', 'Agilent High Sensitivity DNA Bioanalyzer',
                             K.CONDITION, source=recovery_qc_source)
        analyzed = g.product('recovery_qc_sample', 'Library aliquot used for the post-selection check',
                             K.QC, state=aliquot.state)
        profile = g.product('recovery_qc_result', 'Post-selection analytical library profile',
                            K.CONDITION)
        g.react('measure_recovery_qc', 'Check the recovered library on the Bioanalyzer',
                S.GENERIC, ((aliquot, R.TEMPLATE), (device_qc, R.CONDITION)), (analyzed, profile),
                changes_molecule=False, source=recovery_qc_source)
        g.mark_terminal(Terminal(analyzed.id, Disposition.QC, 'Separate analytical sample.'))
        g.declare_reviewed_scope(('allocate_recovery_qc', device_qc.id, 'measure_recovery_qc'),
                                 recovery_qc_source)
        selected = retained
    sequencing_source = 'Published Ribo-ITP Methods, library preparation, PMC10307641'
    platform = 'Illumina HiSeq 2500' if selected_human_mnase else 'Illumina NovaSeq 6000'
    if selected_human_mnase:
        sequencing_source = human_mnase_source + '; matched original SRA XML for SRX20001809'
    device = g.input('sequencing_platform', platform, K.CONDITION, source=sequencing_source)
    x = g.product('sequencing_submission', 'Size-selected Ribo-ITP library submitted for sequencing',
                  K.LIBRARY, state=selected.state, source=sequencing_source)
    g.react('submit_library', 'Submit the recovered library to the ' + platform, S.GENERIC,
            ((selected, R.TEMPLATE), (device, R.CONDITION)), (x,),
            changes_molecule=False, source=sequencing_source)
    g.declare_reviewed_scope((device.id, 'submit_library', x.id), sequencing_source)
    limitation = ('The analysis extracts bases 1–12 as the UMI, drops '
                  'RT-derived bases 13–16 and trims the reported 3′ adapter motif. Downstream '
                  'analysis uses 29–35 nt footprints after processing. Physical index, priming '
                  'and junction geometry remain open.')
    if selected_human_mnase:
        g.sequence(x, SequencingPlan(
            acquired_roles=('Read 1',), read_uses={'Read 1': 'extract_then_include'},
            deposited_reads=tuple(DepositedReadLayout(run, (('Read 1', length),),
                                   'https://www.ncbi.nlm.nih.gov/sra/' + run)
                                  for run, length in (('SRR24205228', 101), ('SRR24205229', 60))),
            limitation=limitation+' The two matched HiSeq 2500 runs for GSM7182544 contain fixed '
                       '101-base and 60-base Read 1 sequences respectively. The article names '
                       'NovaSeq 6000 at study scope. Instrument cycles and index acquisition remain open.'))
    elif mode == '100_cell_mnase':
        g.sequence(x, SequencingPlan(
            acquired_roles=('Read 1',), read_uses={'Read 1': 'extract_then_include'},
            limitation=limitation+' GEO GSM5622911 identifies the 100-cell K562 preparation. Its '
                       'SRX12578706 runs SRR16299886 and SRR16299887 are listed as single-end '
                       'with 100 mean bases per deposited spot. The instrument cycle mask remains open.'))
    else:
        g.sequence(x, SequencingPlan(acquisition='unspecified', limitation=limitation))
    g.add_source_item(SourceItem(
        'pending', 'Historical D-Plex kit revision and native library geometry',
        'Supplementary Fig. 1 source-data lane descriptions identify marker mobility '
        'controls. Published library Methods assign modules by sample class. The historical '
        'core kit primer orders, complete end geometry, index members and acquired run geometry '
        'remain open.'))
    return g

def protocol_graph():return graph_for_mode()
def selftest():
    from xml.etree import ElementTree

    from checks import Check,Source,have
    from storage import sources_root
    c=Check();marker=BlockedMarkerDNA(MARKERS[0][1]);r=SelectedRPF('ACGU')
    c('ActualddCnucleotideaddsCnotmereannotation',marker.sequence,MARKERS[0][1]+'C')
    try:marker.extend_at_three_oh('A');bad=False
    except ValueError:bad=True
    c('Selected3OHextensioncannoteraseblockedddC',bad,True)
    c('Selected3phosphateremovalretainsRNAsequence',r.dephosphorylate().sequence,r.sequence)
    try:r.tail(2);bad=False
    except ValueError:bad=True
    c('TailconstructorrejectsselectedblockedRPF',bad,True)
    c('TailingpreservesoriginalRPF',r.dephosphorylate().tail(2).sequence,'ACGUAA')
    g=protocol_graph();c('PCR uses the volume-adjusted production half',
      (g.steps['replace_cdna_volume'].inputs[0].material, g.steps['pcr'].inputs[0].material),
      ('cdna_half', 'cdna_for_pcr'))
    c('Production pool consumes libraries and the analytical pooling estimate',
      tuple((port.material, port.role) for port in g.steps['pool'].inputs),
      (('production_library', R.TEMPLATE), ('other_libraries', R.TEMPLATE),
       ('target_peak_estimate', R.CONDITION)))
    c('Online protocol reserves the other cDNA half as frozen backup',g.terminals['cdna_remainder'].disposition,Disposition.STORED)
    c('RNaseIusesSDSandPAGEratherthanMNaseEGTA/BluePippin','SDS' in graph_for_mode('single_cell_rnasei').steps['quench'].label and 'PAGE' in graph_for_mode('single_cell_rnasei').steps['size_select'].label,True)
    c('UMIhasstructuredmeaning',umi_inventory().strands['umi_adapter'].segs[0].feature.role,'umi')
    p=Source(sources_root()/'ribo-itp__10.1038+s41586-023-06228-9'/'s41586-023-06228-9_supp_41586_2023_6228_MOESM9_ESM.xlsx.txt','get_sources --slugs ribo-itp__10.1038+s41586-023-06228-9')
    if have(c,p,label='publishedmarkeroriginal'):
        t=p.path.read_text();c('BothwholemodifiedsourceDNAmarkers',all(w in t for w,b in MARKERS),True)
    c('Bioanalyzer receives the diluted analytical aliquot',
      g.steps['bioanalyzer_assay'].inputs[0].material,'qc_library_diluted')
    c('Pooling uses the retained production material',
      g.steps['pool'].inputs[0].material,'production_library')
    c('The selected human MNase replicate uses the submitted UDI, size window and platform',
      ('unique dual-index' in g.materials['pcr_primer_stock'].label,
       '183–217' in g.steps['size_select'].label, g.materials['sequencing_platform'].label),
      (True, True, 'Illumina HiSeq 2500'))
    c('Matched archive declares one application read without assigning run cycles',
      (g.sequencing['sequencing_submission'].acquired_roles,
       g.sequencing['sequencing_submission'].read_lengths),
      (('Read 1',), {}))
    archive = Source(p.path.parent / 'sra-SRR24205228-full.xml',
                     'Original SRA XML for the GSM7182544 experiment')
    if have(c, archive, label='Original SRA XML for both MNase runs'):
        records = ElementTree.parse(archive.path).findall('.//RUN')
        c('Both matched runs have one fixed archived read',
          {run.attrib['accession']: [(int(read.attrib['average']), float(read.attrib['stdev']))
                                    for read in run.findall('Statistics/Read')]
           for run in records},
          {layout.accession: [(length, 0) for _, length in layout.reads]
           for layout in g.sequencing['sequencing_submission'].deposited_reads})
    c('PCR retains the selected first-copy tail and footprint intervals',
      tuple(g.materials['pcr_product'].state.strands['top'].segs[:3]),
      tuple(g.materials['cdna_for_pcr'].state.strands['first cDNA'].segs[:3]))
    library = g.materials['pcr_product'].state.strands['bottom']
    c('Guide-compatible Read 1 orientation puts the twelve-base UMI before the four RT bases',
      (library.segs[1].feature.role, len(library.segs[1].top), len(library.segs[2].top)),
      ('umi', 12, 4))
    c('RT catalyst is produced from actual supply inventory',g.producer_of('rt_catalyst').id,'rt_inventory')
    c('RT consumes supplied nucleotide class','rt_nts' in tuple(z.material for z in g.steps['rt'].inputs),True)
    c('PCR consumes supplied polymerase and nucleotides',{'pcr_polymerase','pcr_nts'} <= {z.material for z in g.steps['pcr'].inputs},True)
    c('Final recovered production retains library kind',g.materials['size_select_kept'].kind,K.LIBRARY)
    c('EGTA is molecular and separate from operating conditions',g.materials['quench_reagent'].kind,K.MOLECULAR)
    c.report()
if __name__=='__main__':selftest()


PAGE_FILE = 'ribo-itp.html'


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import deposited_read_layouts, sequencing_limitation
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    endpoint = 'sequencing_submission'
    plan = graph.sequencing[endpoint]
    workflow = Workflow(MolecularState('Recovered selected RNA footprint',
                                       tuple(graph.materials['dephosphorylate_product'].state.rows())),
                        track_graph=False)
    for product, label, note in (
        ('poly_a_product', 'Add a poly(A) tail to the footprint',
         'End repair provides a 3′ hydroxyl for tailing.'),
        ('cdna_mix', 'Copy the footprint and template-switch',
         'The inferred dT contact is anchored in the added poly(A) tail.'),
        ('pcr_product', 'Amplify the selected cDNA aliquot',
         'The footprint and tail-derived interval remain together. The study trims four bases '
         'after the UMI. The later kit guide supports the illustrated regional orientation.'),
        ('sequencing_submission', 'Recover the size-selected library',
         'The selected K562 replicate is assigned to the unique dual-index module and the 183–217 bp size window in its GEO preparation record.'),
    ):
        state = graph.materials[product].state
        workflow.react(label, state.rows() if isinstance(state, Scene) else state, note=note)
    return "\n".join((
        head('Ribo-ITP'), '<main class="wrap"><h1>Ribo-ITP</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', None,
                                   'Extract the 12-base UMI, drop the next 4 bases, and retain '
                                   'the footprint after 3′ trimming.', 'extract_then_include'),),
                        'The selected K562 replicate has two HiSeq 2500 archive runs with fixed '
                        '101- and 60-base reads. The study reports NovaSeq 6000 at study scope. '
                        'The sequencing primer sites and index acquisition remain open.'),
        info('Read 1 carries a 12-base molecular identifier and the retained footprint. '
             'A dual-index primer module contributes separate sample identifiers. The '
             'acquisition of index reads remains open.'),
        panel(graph.materials['production_library'].state.rows(), cls='long',
              caption='INFERRED — size-selected footprint library and its local Read 1 intervals'),
        '<h2>Convert the recovered footprints into a DNA library</h2>',
        workflow_panel(workflow),
        '<details><summary>Read processing, the two runs and source boundaries</summary>',
        info('The study trims the reported 3′ motif <code>AAAAAAAAAACAAAAAAAAAA</code> and uses '
             '29–35 nt footprints after processing.'),
        deposited_read_layouts(plan),
        sequencing_limitation(plan),
        info('Supplementary Table 7 in the main article '
             'links to the MOESM9 workbook titled Supplementary Table 5. The model uses '
             'the fluorescent DNA marker rows from that linked workbook. The Methods identify '
             'the buffer workbook MOESM8 as Supplementary Table 6, while the workbook calls '
             'itself Supplementary Table 4. The lysis step uses the workbook’s Ribo-ITP '
             'working solution row, distinct from its monosome-isolation buffer.'), '</details>',
        '<details><summary>Full single-cell preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, endpoint)), '</details>',
        '<details><summary>Analytical profile used for pooling</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'bioanalyzer_aliquot', stop_steps={'assay_split'}), reference=True),
        '</details></main>',
    ))
