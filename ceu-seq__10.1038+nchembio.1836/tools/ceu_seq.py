"""CeU-seq probe chemistry and partial production-library review."""
from copy import deepcopy
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_model import role
from restriction import RestrictionEnzyme
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry, circularize_ssdna
from illumina import TRUSEQ_P5_FULL, PE_PCR_PRIMER_2
import seqprimers as sp
from protocol_graph import AnnotationSlot,DepositedReadLayout,DetailView,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceCoverage,SourceItem,SourceClaim,SourceDiscrepancy
PAGE_FILE = 'ceu-seq.html'
TITLE = 'CeU-seq — probe chemistry and cDNA linearization'
GEO = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1554813'
DEPOSIT = DepositedReadLayout('SRR1663494', (('Read 1', 51),),
                             'https://www.ncbi.nlm.nih.gov/sra/SRR1663494')
BAMHI_REFERENCE = 'https://www.neb.com/en-au/products/r0136-bamhi'
PUBLISHED_METHODS = 'https://www.researchgate.net/publication/278330874_Chemical_pulldown_reveals_dynamic_pseudouridylation_of_the_mammalian_transcriptome'
RT_HANDLE = 'AGATCGGAAGAGCGTCGTGGATCCTGAACCGCTC'
CUT = 'GTTCAGGATCCACGACGCTCTTCAAAA'
LINKER = 'UGAGAUCGGAAGAGCGGUUCAG'
RT_CONTACT = 11
ICLIP = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC3000544/'
ICLIP_SUPPLEMENT = 'König et al. 2010 published Supplementary Methods pp. 2–4 (PDF pp. 15–17)'
BAMHI = RestrictionEnzyme('BamHI', 'GGATCC', 1, 5)
SOURCE='Li et al.2015 DOI10.1038/nchembio.1836; publisher SI FigS2(b), S3 caption, Supplementary NoteS21–S22; Online Methods, Library construction'
VERSION_OF_RECORD = 'https://www.nature.com/articles/nchembio.1836'
PCR_REVIEW = ('Published Online Methods, Library construction (nature.com version of record, re-read 2026-12-20): '
              'both PCR primer orders printed in full; König et al. 2010 Supplementary Methods pp. 2–4 give the '
              'same P5/P3 Solexa orders for the BamHI-opened iCLIP cDNA. The P5 3′ end pairs 19 bases with the '
              'RT-primer handle at the opened 3′ end; the P3 (P7) 3′ end pairs 20 bases with the copy of the '
              'cut-site handle plus the RT-copied linker bases on the first P5 copy.')
ACQUISITION_REVIEW = ('Published Online Methods, Library construction and CeU-Seq data preprocessing: Illumina HiSeq 2000 '
                      'or HiSeq 2500, single-end 50-base reads, samples demultiplexed by the inline RT-primer barcode and '
                      'two post-barcode bases removed; the P3 PCR primer carries no index, so no index read exists. '
                      'GSM1554813/SRR1663494 identify the selected HiSeq 2500 run. Read 1 uses the standard Illumina '
                      'Read 1 sequencing primer site built by the P5 primer (vendor chemistry, inferred).')

@dataclass(frozen=True)
class ProbeSite:
    residue: str
    n3_cmc: bool=False
    biotin_clicked: bool=False
    rna_backbone_retained: bool=True
    def __post_init__(self):
        if self.residue not in {'Psi','U','I'}:raise ValueError('only source probe classes represented')
        if self.n3_cmc and self.residue!='Psi':raise ValueError('selected FigS2 probe path has no U/I cross-reactive adduct')
        if self.biotin_clicked and not self.n3_cmc:raise ValueError('click requires azido-CMC-bearing probe in this selected path')
        if not self.rna_backbone_retained:raise ValueError('label/click does not delete RNA residue')
    def label_selected(self):return replace(self,n3_cmc=self.residue=='Psi')
    def click_selected(self):
        if not self.n3_cmc:raise ValueError('selected RNA-associated click requires N3-CMC adduct')
        return replace(self,biotin_clicked=True)

def protocol_graph():
    g=ProtocolGraph(TITLE, authority=SOURCE + '; author-deposited GSM1554813 extraction and library metadata',
                    representation='published_instance')
    adapted = prepare_linker_bearing_rna(g)
    add_linearization(g, add_cdna_preparation(g, adapted))
    g.add_source_item(SourceItem(
        'native_pcr_occupancy', 'Study-specific occupied PCR geometry',
        'Published Online Methods give both oligo orders and explain modifications to '
        'the König iCLIP architecture. Conditional checks on successive local strand '
        'references do not establish native occupancy or complete molecular products.'))
    g.add_source_item(SourceItem(
        'native_ceu_acquisition', 'Native single-end run and assigned read/index contacts',
        'The selected GSM1554813 recipe reports 50-base single-end sequencing. The '
        'linked SRR1663494 archive stores one fixed 51-base read per spot. Native cycles, '
        'read-primer occupancy and physical index acquisition remain open.'))
    g.cover_source_item(SourceCoverage('native_pcr_occupancy', 'modelled', 'pcr'))
    g.cover_source_item(SourceCoverage('native_ceu_acquisition', 'modelled', 'submit_ceu_library'))
    return g.require_publishable()


def prepare_linker_bearing_rna(graph):
    source = PUBLISHED_METHODS + ' (Online Methods: CeU-Seq and Library construction)'
    current = graph.input('production_mrna',
                          'Prepared poly(A)-enriched, rRNA-depleted HEK293T RNA',
                          K.MOLECULAR, primary=True, source=GEO)
    reviewed = [current.id]

    def treat(key, label, kind, reagent, reagent_kind, reagent_role, product, *, conditions=None):
        nonlocal current
        stock = graph.input(key + '_stock', reagent, reagent_kind)
        output = graph.product(key + '_product', product, K.MOLECULAR)
        inputs = [(current, R.TEMPLATE), (stock, reagent_role)]
        if conditions:
            condition = graph.input(key + '_conditions', conditions, K.CONDITION)
            inputs.append((condition, R.CONDITION))
            reviewed.append(condition.id)
        graph.react(key, label, kind, inputs, (output,))
        reviewed.extend((stock.id, key))
        current = output

    def recover(key, label, kind, reagent, product, waste, *, state=None):
        nonlocal current
        stock = graph.input(key + '_stock', reagent, K.SELECTION)
        output = graph.product(key + '_product', product, K.MOLECULAR, state=state)
        excluded = graph.product(key + '_removed', waste, K.WASTE)
        graph.react(key, label, kind, ((current, R.TEMPLATE), (stock, R.SELECTION)),
                    (output, excluded))
        graph.discard(excluded, 'Physical fraction outside the selected production route.')
        reviewed.extend((stock.id, key))
        current = output

    treat('fragment_rna', 'Fragment the enriched mRNA', S.FRAGMENTATION,
          'Magnesium RNA fragmentation buffer', K.CONDITION, R.CONDITION,
          'Fragmented production RNA')
    recover('recover_fragments', 'Desalt and concentrate the fragmented RNA', S.CLEANUP,
            'Ethanol precipitation', 'Recovered RNA fragments', 'Removed precipitation liquid')
    treat('denature_fragments', 'Heat the RNA fragments in EDTA, then chill', S.THERMAL_TREATMENT,
          'Source EDTA denaturation and chilling condition', K.CONDITION, R.CONDITION,
          'Denatured RNA fragments')
    treat('label', 'React the RNA with N₃-CMC', S.CHEMICAL_CONVERSION,
          'N₃-CMC reagent in BEU buffer', K.MOLECULAR, R.STRUCTURAL,
          'CMC-treated RNA and residual labelling reagent',
          conditions='Source RNA-labelling incubation')
    recover('remove_cmc', 'Recover the RNA and remove free labelling reagent', S.CLEANUP,
            'Ethanol precipitation', 'Recovered CMC-treated RNA', 'Removed precipitation liquid')
    treat('carbonate', 'Treat the recovered RNA with carbonate', S.CHEMICAL_CONVERSION,
          'Sodium carbonate buffer', K.CONDITION, R.CONDITION,
          'RNA after selective removal of labile adducts')
    recover('recover_carbonate', 'Recover RNA after carbonate treatment', S.CLEANUP,
            'Ethanol precipitation and water resuspension', 'Recovered labelled RNA',
            'Removed precipitation liquid')
    treat('click', 'Attach DBCO–PEG4–biotin to selected azide-bearing RNA', S.CHEMICAL_CONVERSION,
          'DBCO–PEG4–biotin', K.MOLECULAR, R.STRUCTURAL,
          'Clicked RNA mixture including biotin-conjugated Ψ',
          conditions='Source incubation in water')
    recover('recover_clicked', 'Recover the RNA after biotin conjugation', S.CLEANUP,
            'Ethanol precipitation and water resuspension', 'Recovered clicked RNA',
            'Removed precipitation liquid')
    recover('capture', 'Capture biotin-bearing RNA on C1 streptavidin beads', S.AFFINITY_CAPTURE,
            'Prepared C1 streptavidin beads in source binding buffer',
            'Captured RNA on beads', 'Non-retained capture liquid')
    recover('capture_wash', 'Wash C1 beads four times in the source wash buffer', S.CLEANUP,
            '150 mM NaCl, 1 mM EDTA and 10 mM Tris pH 7.5',
            'Beads carrying captured RNA after four washes', 'Removed capture washes')
    recover('capture_pnk_wash', 'Wash the retained beads once in PNK wash buffer', S.CLEANUP,
            '10 mM MgCl₂, 0.2% Tween-20 and 20 mM Tris pH 7.5',
            'Washed bead-bound RNA for phosphatase treatment', 'Removed PNK wash')
    treat('rna_dephosphorylate', 'Dephosphorylate the captured RNA 3′ ends',
          S.DEPHOSPHORYLATION, 'Shrimp alkaline phosphatase', K.CATALYST, R.CATALYST,
          'Bead-bound RNA after 3′ end treatment')
    rna = role('Enriched RNA insert')
    substrate = Scene()
    substrate.strand('RNA', (rna,), mod3='OH', label='Representative dephosphorylated RNA end')
    substrate.ligation_end('RNA', rna.name, kind='single-strand', polarity='3-prime')
    recover('sap_wash', 'Wash the phosphatase-treated beads twice with high-salt buffer',
            S.CLEANUP, 'Source high-salt wash buffer',
            'High-salt-washed bead-bound RNA', 'Removed high-salt washes', state=substrate)
    recover('sap_pnk_wash', 'Rinse the retained beads with PNK wash buffer', S.CLEANUP,
            'Source PNK wash buffer', 'PNK-rinsed bead-bound RNA', 'Removed PNK rinse',
            state=substrate)
    recover('sap_ligation_wash', 'Exchange the beads into RNA ligation buffer', S.CLEANUP,
            'Source RNA ligation buffer', 'Bead-bound RNA prepared for ligation',
            'Removed buffer exchange liquid', state=substrate)

    linker = Segment('Published RNA linker', LINKER)
    linker_view = Scene()
    linker_view.strand('linker', (linker,), mod5='Phos', mod3='Puromycin')
    linker_view.ligation_end('linker', linker.name, kind='single-strand', polarity='5-prime')
    donor = graph.input('rna_linker', 'Published phosphorylated, puromycin-blocked RNA linker',
                        K.ADAPTER, state=linker_view, source=PUBLISHED_METHODS + ' (Library construction)')
    ligase = graph.input('rna_ligase', 'T4 RNA ligase 1', K.CATALYST)
    end_view = Scene()
    end_view.strand('RNA', (rna, linker), mod3='Puromycin',
                    label='INFERRED — RNA bearing the ligated 3′ linker')
    end_view.junction('RNA', rna.name, linker.name)
    joined = graph.product('linker_ligated', 'Linker-bearing RNA in the bead-bound mixture',
                           K.MOLECULAR, state=end_view, inferred=True)
    graph.react('ligate_rna_linker', 'INFERRED — attach the 3′ RNA linker on the beads',
                S.LIGATION, ((current, R.TEMPLATE), (donor, R.STRUCTURAL), (ligase, R.CATALYST)),
                (joined,), geometry=AdapterLigationGeometry.known(
                    'single-strand', substrate, linker_view,
                    statement='The selected RNA 3′ hydroxyl meets the published linker 5′ phosphate. '
                              'Linker structure and perfect occupancy are not inferred.'))
    reviewed.extend((donor.id, ligase.id, 'ligate_rna_linker'))
    current = joined
    recover('linker_wash', 'Wash away excess linker from the bead-bound RNA', S.CLEANUP,
            'Four source wash-buffer rinses', 'Washed linker-bearing RNA mixture',
            'Removed free linker and washes', state=end_view)
    recover('elute_linker_rna', 'Elute reacted RNA from the beads', S.EXTRACTION,
            'Source elution described without a formulation', 'Eluted RNA carrying the linker',
            'Residual beads and components', state=end_view)
    recover('recover_linker_rna', 'Precipitate the eluted RNA for reverse transcription', S.CLEANUP,
            'Ethanol precipitation', 'Recovered linker-bearing RNA',
            'Removed precipitation liquid', state=end_view)
    graph.declare_reviewed_scope(reviewed, source + '; ' + GEO)
    return current


def primer_prefix():
    return (
        role('RT primer 5′ variable bases', length_bp=2),
        Segment('Sample barcode', 'NNNN', placeholder=True,
                feature=feature('ceu_sample_barcode', 'inline_barcode', 'unknown')),
        role('RT primer internal variable bases', length_bp=4),
    )


def add_cdna_preparation(graph, template):
    linker_tail = Segment('RNA linker priming interval', LINKER[-RT_CONTACT:])
    linker_leader = Segment('RNA linker before priming interval', LINKER[:-RT_CONTACT])
    rna = role('Enriched RNA insert')
    paired = Segment('RT primer 3′ contact', RT_HANDLE[-RT_CONTACT:])
    primer_parts = (*primer_prefix(), Segment('Unpaired RT handle', RT_HANDLE[:-RT_CONTACT]), paired)
    primer_view = Scene()
    primer_view.strand('primer', primer_parts, mod5='Phos')
    primer = graph.input('rt_primer', 'Published phosphorylated barcode RT primer',
                         K.OLIGO, state=primer_view)
    hybrid_view = Scene()
    hybrid_view.strand('RNA', (rna, linker_leader, linker_tail), mod3='Puromycin')
    hybrid_view.anneal('primer', primer_parts, to='RNA', pair=(paired.name, linker_tail.name),
                       mod5='Phos', unpaired=tuple(part.name for part in primer_parts[:-1]))
    primed = graph.product('rt_primed_rna', 'Selected primer–linker hybrid',
                           K.MOLECULAR, state=hybrid_view, inferred=True)
    rt_source = PUBLISHED_METHODS + ' (Online Methods: Library construction, RT and PAGE)'
    bound_primer = graph.product('bound_rt_primer', 'Primer contribution in the annealed hybrid',
                                 K.OLIGO, state=primer.state, source=rt_source)
    graph.react('prime_rt', 'INFERRED — pair the RT primer with the RNA linker',
                S.HYBRIDIZATION, ((template, R.TEMPLATE), (primer, R.STRUCTURAL)),
                (primed, bound_primer), source=rt_source)
    linker_copy = Segment('Copy of the remaining linker bases',
                          revcomp(linker_leader.top.replace('U', 'T')), inferred=True)
    insert_copy = role('RNA-derived cDNA; stop position unassigned')
    copied_parts = (linker_copy, insert_copy)
    cdna_view = Scene()
    cdna_view.strand('cDNA', (*primer_parts, *copied_parts), mod5='Phos', mod3='OH',
                     label='Selected first-strand cDNA')
    rt = graph.input('superscript_iii', 'SuperScript III reverse transcriptase', K.CATALYST)
    reaction = deepcopy(cdna_view)
    reaction.strand('parental RNA', (rna, linker_leader, linker_tail), mod3='Puromycin',
                    label='Original RNA in the first-strand preparation')
    reaction.blank('parental RNA')
    cdna = graph.product('first_cdna', 'First-strand cDNA preparation', K.MOLECULAR,
                         state=reaction, inferred=True)
    graph.react('reverse_transcribe', 'Reverse transcribe linker-bearing RNA',
                S.REVERSE_TRANSCRIPTION,
                ((primed, R.TEMPLATE), (bound_primer, R.STRUCTURAL), (rt, R.CATALYST)),
                (cdna,), source=rt_source)
    gel = graph.input('denaturing_gel', '6% denaturing urea PAGE', K.SELECTION, source=rt_source)
    selected_region = graph.product('selected_cdna_region', 'Urea-PAGE region containing selected first-strand cDNA',
                                    K.MOLECULAR, state=cdna_view)
    excluded = graph.product('excluded_rt_material', 'Excluded gel material including excess primer',
                             K.WASTE)
    graph.react('select_cdna', 'Select first-strand cDNA and exclude excess RT primer',
                S.SELECTION, ((cdna, R.TEMPLATE), (gel, R.SELECTION)), (selected_region, excluded),
                changes_molecule=False, source=rt_source)
    selected = graph.product('selected_cdna', 'Gel-recovered cDNA', K.MOLECULAR, state=selected_region.state)
    residual_gel = graph.product('residual_rt_gel', 'Gel material outside the recovered cDNA', K.WASTE)
    graph.react('recover_first_cdna', 'Recover the selected first-strand cDNA before circularization',
                S.CLEANUP, ((selected_region, R.TEMPLATE),), (selected, residual_gel),
                changes_molecule=False, source=rt_source)
    graph.discard(excluded, 'Excluded by denaturing gel purification.')
    graph.discard(residual_gel, 'Residual gel material and unassigned recovery losses.')
    ligase = graph.input('circligase_ii', 'CircLigase II', K.CATALYST)
    circle_view = circularize_ssdna(Construct([*primer_parts, *copied_parts]),
                                    five_prime_phosphate=True)
    circle = graph.product('polished_circle', 'Circular CeU-seq cDNA after CircLigase II',
                           K.MOLECULAR, state=circle_view, inferred=True)
    graph.react('circularize_cdna', 'INFERRED — close the selected cDNA strand',
                S.CIRCULARIZATION, ((selected, R.TEMPLATE), (ligase, R.CATALYST)), (circle,),
                geometry=CircularizationGeometry.known(
                    'single-strand intramolecular ligation',
                    statement='The selected strand retains the 5′ phosphate provided by the RT primer.'))
    reagent = graph.input('circle_cleanup', 'Ethanol precipitation', K.SELECTION)
    recovered = graph.product('recovered_circle', 'Recovered cDNA circle', K.MOLECULAR,
                              state=circle_view)
    waste = graph.product('circle_cleanup_waste', 'Separated precipitation workup', K.WASTE)
    graph.react('recover_circle', 'Recover circularized cDNA by ethanol precipitation',
                S.CLEANUP, ((circle, R.TEMPLATE), (reagent, R.SELECTION)), (recovered, waste))
    graph.discard(waste, 'Precipitation workup fractions; recovery remains unquantified.')
    graph.declare_reviewed_scope(
        ('rt_primer', 'prime_rt', 'bound_rt_primer', 'superscript_iii', 'reverse_transcribe',
         'denaturing_gel', 'select_cdna', 'recover_first_cdna', 'circligase_ii', 'circularize_cdna',
         'circle_cleanup', 'recover_circle'),
        PUBLISHED_METHODS + ' (Library construction); ' + ICLIP + ' (iCLIP analyses)',
    )
    return recovered, copied_parts


def add_linearization(graph, prepared):
    circle, copied_parts = prepared
    cut_oligo = graph.input('cut_oligo', 'Published cut oligo', K.OLIGO,
                            state=Construct([Segment('Cut oligo', CUT)]),
                          source=PUBLISHED_METHODS + ' (Library construction)')
    bamhi = graph.input('bamhi', 'BamHI', K.CATALYST)
    cdna_site = Segment('RT-derived cDNA window', RT_HANDLE[6:29], inferred=True)
    paired_cut = Segment('Paired cut-oligo interval', CUT[:23])
    duplex = Scene()
    duplex.strand('cDNA', (cdna_site,), label='Local cDNA circle window')
    oligo_tail = Segment('Unpaired cut-oligo tail', CUT[23:])
    duplex.anneal('cut', (paired_cut, oligo_tail),
                  to='cDNA', pair=(paired_cut.name, cdna_site.name),
                  label='Published cut oligo', unpaired=(oligo_tail.name,))
    hybrid = graph.product('hybrid', 'Retained indexed cDNA circle with the cut oligo at its BamHI window',
                            K.MOLECULAR, state=circle.state)
    graph.react('cut_oligo_annealing', 'INFERRED — cut-oligo pairing across the BamHI site',
                S.HYBRIDIZATION, ((circle, R.TEMPLATE), (cut_oligo, R.STRUCTURAL)), (hybrid,))
    graph.annotate(DetailView(
        'cut_oligo_annealing', 'INFERRED — local BamHI duplex in the retained circle',
        'The published cut oligo pairs at the RT-derived window. The same circular cDNA '
        'carries the inline barcode until BamHI opens it.',
        state=duplex,
    ))

    cut_offset = RT_HANDLE.index(BAMHI.site) + BAMHI.top_cut
    linear_view = Scene()
    linear_view.strand('cDNA', (
        Segment('RT-derived handle at the new 5′ side', RT_HANDLE[cut_offset:], inferred=True),
        *copied_parts,
        *primer_prefix(),
        Segment('RT-derived handle at the new 3′ side', RT_HANDLE[:cut_offset], inferred=True),
    ), label='Linear cDNA', mod5='P', mod3='OH')
    linear = graph.product('linear_cdna', 'Opened cDNA circle, selected cut-site geometry',
                           K.MOLECULAR, state=linear_view)
    graph.react('linearize', 'INFERRED — BamHI opens the cDNA circle', S.DIGESTION,
                ((hybrid, R.TEMPLATE), (bamhi, R.CATALYST)), (linear,))
    forward = graph.input('pcr_forward', 'Published P5 PCR primer', K.OLIGO,
                          state=Construct([Segment('P5 PCR primer', TRUSEQ_P5_FULL)]),
                          source=PUBLISHED_METHODS + ' (Library construction)')
    reverse = graph.input('pcr_reverse', 'Published P7 PCR primer', K.OLIGO,
                          state=Construct([Segment('P7 PCR primer', PE_PCR_PRIMER_2)]),
                          source=PUBLISHED_METHODS + ' (Library construction)')
    opened = Construct(linear_view.strands['cDNA'].segs, name='Selected opened CeU-seq cDNA')
    first_copy = PrimerExtension(opened, forward.state, 19,
                                 'The terminal 19 bases of P5 pair to the opened reference strand.')
    second_copy = PrimerExtension(first_copy.product(), reverse.state, 20,
                                  'The terminal 20 bases of P7 pair to the first full copy.')
    polymerase = graph.input('pcr_polymerase', 'PCR polymerase; original stock unassigned', K.CATALYST)
    daughter = second_copy.product('Conditional CeU-seq PCR daughter')
    duplex_parts = [
        replace(part, inferred=True, bottom=None,
                top=('X' * part.length_bp if part.length_bp else 'XXX...XXX'))
        if part.is_role_token() else replace(part, inferred=True)
        for part in daughter
    ]
    duplex_view = Scene.duplex(duplex_parts, label='INFERRED — CeU-seq PCR amplicon')
    duplex_view.note('top', 'Both primer contacts follow the published orders; the RNA insert and RT stop are symbolic.')
    duplex_view.strand('possible original cDNA', linear.state.strands['cDNA'].segs,
                       label='Possible original opened cDNA in the PCR reaction')
    selected_duplex_view = Scene.duplex(duplex_parts, label='INFERRED — gel-selected CeU-seq library')
    amplified = graph.product('amplified_cdna', 'CeU-seq PCR products with a conditional duplex',
                              K.MOLECULAR, state=duplex_view, inferred=True)
    graph.react('pcr', 'Amplify the opened cDNA preparation', S.PCR,
                ((linear, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                 (polymerase, R.CATALYST)), (amplified,),
                geometry=StrandPCRGeometry(
                    linear.state,
                    (PCRStrandContact('cDNA', forward.id, first_copy.primer,
                                      first_copy.anneal_nt),),
                    'The published P5 primer pairs with the RT-primer handle at the 3′ end of '
                    'the cDNA reopened at the BamHI site. The published P7 primer then pairs '
                    'with the first P5 copy (detail view). Insert length is variable.'))
    graph.annotate(DetailView('pcr', 'INFERRED — P7 on the full P5 copy',
                              second_copy.statement, state=second_copy))
    gel = graph.input('library_gel', '8% TBE gel for final PCR product purification', K.SELECTION)
    retained = graph.product('purified_cdna', 'Gel-purified CeU-seq PCR product',
                             K.LIBRARY, state=selected_duplex_view, inferred=True)
    excluded = graph.product('library_gel_reject', 'Excluded gel material and cleanup fractions', K.WASTE)
    selected = graph.product('selected_cdna_gel_region', 'Excised region containing the cDNA library',
                             K.MOLECULAR, state=selected_duplex_view, inferred=True)
    gel_source = PUBLISHED_METHODS + ' (Online Methods: Library construction)'
    graph.react('select_pcr_gel_region', 'Select the amplified cDNA library on a native gel',
                S.SELECTION, ((amplified, R.TEMPLATE), (gel, R.SELECTION)),
                (selected, excluded), changes_molecule=False, source=gel_source)
    spent_gel = graph.product('spent_library_gel', 'Gel matrix outside the recovered cDNA', K.WASTE)
    graph.react('purify_pcr', 'Recover cDNA from the selected gel region', S.CLEANUP,
                ((selected, R.TEMPLATE),), (retained, spent_gel),
                changes_molecule=False, source=gel_source)
    graph.discard(spent_gel, 'Residual gel and unassigned recovery losses.')
    graph.discard(excluded, 'Physical gel purification; excluded composition and recovery remain open.')
    acquisition_source = PUBLISHED_METHODS + ' (Library construction); GSM1554813 and linked SRR1663494'
    hiseq = graph.input('hiseq_2500', 'Illumina HiSeq 2500 single-end 50-base run (selected deposit)',
                        K.CONDITION, source=acquisition_source)
    loaded = graph.product('loaded_cdna', 'Retained CeU-seq library at single-end acquisition',
                           K.LIBRARY, state=retained.state, inferred=retained.inferred)
    graph.react('submit_ceu_library', 'Submit the gel-purified CeU-seq library for sequencing',
                S.GENERIC, ((retained, R.TEMPLATE), (hiseq, R.CONDITION)), (loaded,),
                changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((hiseq.id, 'submit_ceu_library', loaded.id),
                                 acquisition_source + '; ' + ACQUISITION_REVIEW)
    read_reference = Construct(loaded.state.strands['top'].segs,
                               name='Inferred gel-selected CeU-seq library')
    read_primer = sp.TRUSEQ['R1']
    graph.sequence(loaded, SequencingPlan(
        library=read_reference, primers=(read_primer,),
        acquired_roles=('Read 1',),
        read_lengths={'Read 1': 50},
        read_uses={'Read 1': 'extract_then_include'},
        deposited_reads=(DEPOSIT,),
        limitation='Demultiplex by the inline barcode and remove the two post-barcode bases before '
                   'transcriptome alignment. The published Methods and GSM1554813 specify 50-base '
                   'single-end sequencing; the linked HiSeq 2500 archive run SRR1663494 stores one '
                   'fixed 51-base read per spot. The Read 1 primer is the standard Illumina primer '
                   'whose site the P5 PCR primer supplies (inferred). The unindexed P7 primer means '
                   'no index read was acquired.',
    ))
    graph.annotate(SourceDiscrepancy(
        retained.id, 'Reported acquisition and archive length',
        (SourceClaim('GSM1554813, Extraction protocol', '50-base single-end sequencing'),
         SourceClaim('SRR1663494, official SRA run statistics',
                     'One fixed 51-base read per spot, with zero length standard deviation')),
        'Model the published 50-base single-end recipe and record the 51-base archive separately.',
        'The source values describe the reported recipe and the deposited spots, respectively.',
        'The reason for the one-base difference is unresolved.',
        slot=AnnotationSlot.SEQUENCING,
    ))
    graph.declare_reviewed_scope(
        ['polished_circle', 'cut_oligo', 'bamhi', 'cut_oligo_annealing', 'linearize',
         'pcr_forward', 'pcr_reverse', 'pcr_polymerase', 'pcr', 'library_gel', 'select_pcr_gel_region', 'purify_pcr', 'purified_cdna'],
        PUBLISHED_METHODS + ' (Online Methods, Library construction); ' + GEO +
        ' (WT_Pulldown_Rep1); ' + ICLIP_SUPPLEMENT +
        '; BamHI recognition and cut positions from ' + BAMHI_REFERENCE + '; ' + PCR_REVIEW,
    )


def render_page():
    from page import head
    from protocol_views import assemble_page, SequencingReadout, SourceRead

    graph = protocol_graph()
    start = graph.materials['recover_linker_rna_product']
    route = Workflow(MolecularState('Recovered pseudouridine-enriched RNA with its 3′ linker',
                                    tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('first_cdna', 'Reverse transcription copies the RNA from its linked end',
         'The biotin–CMC–Ψ adduct can stop the copy one nucleotide 3′ of the RNA site. '
         'The linker-bearing RNA and first-strand DNA are present together.'),
        ('selected_cdna', 'The gel retains the first-strand DNA',
         'The retained strand carries the RT-primer phosphate and its inline barcode.'),
        ('recovered_circle', 'Close the recovered single-stranded cDNA',
         'The copied RNA region and primer-derived barcode travel together on the circle.'),
        ('linear_cdna', 'Open the DNA circle at the BamHI site',
         'The supplied cut oligo pairs at the selected window to support cleavage. '
         'The barcode now sits next to the RT-primer handle at the new 3′ end.'),
        ('purified_cdna', 'Copy the opened DNA into the retained library',
         'P5 pairs with the RT-primer handle and P7 with the copied cut-site handle. '
         'The product keeps the inline barcode beside the cDNA stop end.'),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(), name=title, note=caption)
    return assemble_page(graph, (
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>CeU-seq labels pseudouridine with an azido-CMC adduct, pulls the labelled RNA down '
        'through a clicked biotin and reads the reverse-transcription stops through a modified '
        'iCLIP library. <a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p><a href="01_ceu_seq.html">Research notes</a></p>',
        '<h2>From the recovered RNA to the retained cDNA library</h2>',
        workflow_panel(route),
        SequencingReadout(
            'loaded_cdna',
            caption='INFERRED — gel-selected CeU-seq library with the published PCR arms and the standard Read 1 site.',
            note='Read 1 starts with four random bases, the four-base sample barcode (cycles 5–8) and two '
                 'further random bases, then the cDNA stop end. An aligned start one nucleotide 3′ of the '
                 'adduct, compared with the mock control, provides evidence for native Ψ.',
            reads=(SourceRead('Read 1', 50,
                              'Four random bases, four-base sample barcode, two trimmed bases and RNA-derived sequence',
                              'extract_then_include'),),
        ),
        AnnotationSlot.SEQUENCING,
        f'<p><a href="{GEO}">WT pulldown sample</a> · '
        f'<a href="{DEPOSIT.source_url}">Matched archive</a></p>',
        '<details><summary>RNA-linker, cut-oligo and PCR contacts; reported read length</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>Full selected pulldown, cDNA and sequencing preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'loaded_cdna')), '</details>',
        '</main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();p=ProbeSite('Psi').label_selected().click_selected()
    c('click appends biotin while preserving labelled RNA residue',(p.residue,p.n3_cmc,p.biotin_clicked,p.rna_backbone_retained),('Psi',True,True,True))
    c('selected source U/I controls preserve original identity',tuple(ProbeSite(x).label_selected().n3_cmc for x in ('U','I')),(False,False))
    try:ProbeSite('Psi').click_selected();bad=False
    except ValueError:bad=True
    c('biotin is not attached before selected azido handle',bad,True)
    graph = protocol_graph()
    closed = graph.materials['recovered_circle'].state
    opened = graph.materials['linear_cdna'].state
    opened_bases = ''.join(seg.top for seg in opened.strands['cDNA'].segs)
    cut_index = closed.sequence.index(BAMHI.site) + BAMHI.top_cut
    c('reopening rotates the verified circle and preserves its complete selected strand',
      opened_bases, closed.sequence[cut_index:] + closed.sequence[:cut_index])
    reopened = opened.strands['cDNA']
    c('The modeled BamHI break gives the opened cDNA a 5′ phosphate and 3′ hydroxyl',
      (reopened.mod5, reopened.mod3), ('P', 'OH'))
    original=Source(sources_root()/'ceu-seq__10.1038+nchembio.1836'/'nchembio.1836_41589_2015_BFnchembio1836_MOESM157_ESM.pdf.txt','publisher FigS2 caption; image separately inspected')
    if have(c,original,label='source figure caption'):
        text=' '.join(original.path.read_text().split())
        c('source distinguishes click conjugation from RNA deletion','Biotin can be conjugated by click chemistry.' in text,True)
    plan = graph.sequencing['loaded_cdna']
    barcode, = sp.feature_spans(plan.library, plan.primers, plan.read_lengths)
    c('Read 1 reads four random bases before the inline barcode (GEO NNNNTCGANN)', barcode.cycles, '5–8')
    article = Source(sources_root()/'ceu-seq__10.1038+nchembio.1836'/'nchembio.1836_article.html.txt',
                     VERSION_OF_RECORD + ' Online Methods, Library construction')
    if have(c, article, label='published Online Methods'):
        text = article.path.read_text()
        c('Published PCR primer orders match the modelled primers',
          (TRUSEQ_P5_FULL in text, PE_PCR_PRIMER_2 in text), (True, True))
        c('Published Methods report 50-base single-end reads',
          'single end reads (50 bp)' in text, True)
    c.report()
if __name__=='__main__':selftest()
