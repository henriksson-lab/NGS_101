"""Source-local bounded partial model; no inherited kit recipe or finished library claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import dataclass,replace
from chemdraw import Construct,MolecularState,Scene,Segment,Workflow,complement_segments,duplex_rows,feature,revcomp,panel,workflow_from_protocol_graph,workflow_panel
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SequencingPlan,DetailView,AnnotationSlot,SourceCoverage,SourceClaim,SourceDiscrepancy
from protocol_views import SequencingReadout, render_annotations, sequencing_limitation
from pcr import PCRGeometry,PCRPrimer
from page import head,info
import illumina as il
from seqprimers import read_spec, read_spec_table
import seqprimers as sp
PAGE_FILE='chem.html'

def unknown(label):return Construct([Segment(label,'[unassembled]',placeholder=True)])
def cleanup(g,key,x,label,procedure,state=None):
    sel=g.input(key+'_selection',procedure,K.SELECTION)
    kept=g.product(key+'_kept',label,K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Physically separated '+key+' rejects',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(sel,R.SELECTION)),(kept,waste))
    g.discard(waste,'Source-described physical separation; purity and quantitative recovery are not assumed')
    return kept

def aliquot(g,key,x,label,*,store_remainder=False):
    chosen=g.product(key+'_chosen',label,K.MOLECULAR,state=x.state)
    rest=g.product(key+'_remainder','Untransferred '+key+' material',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(chosen,rest))
    disposition = Disposition.STORED if store_remainder else Disposition.UNRESOLVED
    reason = "Store the remaining amplified RNA at −80 °C." if store_remainder else "Fate of any untransferred material unresolved."
    g.mark_terminal(Terminal(rest.id, disposition, reason))
    return chosen

def render_page():
    g=protocol_graph()
    endpoint, reporter = ENDPOINTS
    complete = ' data-protocol-complete="true"' if g.publishable else ''
    return '\n'.join([head(TITLE),f'<main class="wrap"{complete}><h1>'+TITLE+'</h1>',
        '<p class="research-notes"><a href="'+NOTE+'">Research notes</a></p>',
        info('Fixed keratinocytes are stained with antibodies carrying a capped, polyadenylated '
             'RNA reporter. Each sorted cell gets a well-specific poly(dT) RT primer, so cellular '
             'mRNA and reporter RNA receive the same cell barcode and random window. CEL-Seq2-style '
             'linear amplification and two PCRs then build an indexed Illumina library. INFERRED — '
             'TruSeq sequencing primers are drawn from Illumina reference sequences. '
             '<a href="#sequencing-readout">Sequencing readout</a>'),
        render_annotations(g, AnnotationSlot.INTRO),
        '<h2>From the cell-barcoded RT to the indexed library</h2>',
        workflow_panel(workflow_from_protocol_graph(
            g, endpoint, stop_steps={'first_rt'},
            omit_unchanged={'oil_separation','second_cleanup','ivt_input','pool',
                            'library_rt_input','preamp_cleanup','index_cleanup',
                            'library_qc_allocation','load_library'}),
            caption='Representative transcript route from the sorted cell to the indexed library'),
        '<details><summary>Antibody–RNA reporter preparation, staining and sorting</summary>',
        workflow_panel(workflow_from_protocol_graph(g, reporter)),
        workflow_panel(workflow_from_protocol_graph(g, endpoint),
                       caption='Full preparation from fixed cells to the loaded library'),
        detail(), '</details>',
        render_annotations(g,AnnotationSlot.AFTER_WORKFLOW),
        SequencingReadout(
            endpoint,
            note='Read 1 starts at the random-octamer end and reads the transcript or the antibody '
                 'reporter, whose 12-base marker, 10-base antibody barcode and 15-base reporter UMI '
                 'are found in that read. Read 2 starts with the RT random window and continues '
                 'into the cell barcode. Index 1 reads the six-base sample index. The software '
                 'swaps the mate names for CEL-Seq2 processing.',
            caption='INFERRED — representative indexed RAID library with TruSeq sequencing primers',
        ).render(g),
        '<details><summary>Reagent provenance and library limits</summary>', info(LIMIT),
        info('The RAID supplement lists dNTPs as part of the Herculase II kit. '
             'Agilent 600675-12 Rev. J0 lists dNTPs separately. The study kit edition remains open.'),
        '</details>',
        '</main>'])

def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Reviewed graph is publishable',g.publishable,True)
    c('Publishable page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
    c('Unreviewed geometry does not assert source absence','[adapter overhang not reported]' in render_page(),False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/SOURCE_FILE
    if p.exists():
        source=''.join(p.read_text().split()).upper()
        for seq in TRANSCRIBED:c('Original transcription '+seq,seq.upper() in source,True)
    else:c.skip('Source transcription','External original unavailable')
    supplement = p.with_name("s41598-018-37977-7_supp_41598_2018_37977_MOESM1_ESM.pdf.txt")
    if supplement.exists():
        c("Complete printed RT example, including terminal V",
          g.materials["rt_primers"].state.top() in "".join(supplement.read_text().split()), True)
    else:
        c.skip("Printed RT example transcription", "External supplement unavailable")
    source_checks(c,g)
    c.report()
from adapter_ligation import AdapterLigationGeometry
TITLE='RAID — fixed-cell RNA reporter capture and indexed library preparation'
NOTE='01_raid.html'
SOURCE='Published PMC6365588 DOI10.1038/s41598-018-37977-7 Methods62–90; published SI FigS2 and Detailed Protocol 2018-05-15 pp. 8–12'
LIMIT='Source RNA reporter and reversible fixation/conjugation are local. The selected ARC primer contact drawings are inferred from the printed orders. Full pCp/linker geometry, the historical F5 filename and actual cell-to-well allocation, complete IVT and library products, and run-primer assignments remain unresolved.'
SOURCE_FILE='s41598-018-37977-7_PMC6365588.xml.txt'
COMPENSATION='GGGAGACCGACGAAACTGTTAACG'
ARC_MARKER='ATCAGTCAACAG'
REPORTER_BEFORE_POLYA = "GCGACGGATGC"
RT_EXAMPLE_HANDLE = "GCCGGTAATACGACTCACTATAGGGGTTCAGACGTGTGCTCTTCCGATCT"
RT_EXAMPLE_CELL_CODE = "CGTCTAAT"
RT_EXAMPLE_TAIL = "T" * 24
SOURCE_OLIGO_EXCEPTIONS = {
    "rt_primers": "The general matcher converts the physical terminal V ambiguity to N. "
                  "The local test compares the full order, including V, with the published supplement p. 8."
}
TRANSCRIBED=(COMPENSATION,ARC_MARKER,REPORTER_BEFORE_POLYA + "A" * 28)
ENDPOINTS=('loaded_library','arc_mixture')


def example_cell_primer(*, anchor="V"):
    return [
        Segment("Source T7 and library handle", RT_EXAMPLE_HANDLE),
        Segment("Printed random window", "N" * 8, placeholder=True,
                feature=feature("raid.cell_rt_umi", "umi", "random",
                                note="Printed random-window width; exact acquired UMI coverage unresolved.")),
        Segment("Printed example cell barcode", RT_EXAMPLE_CELL_CODE,
                feature=feature("raid.cell_barcode", "cell_barcode", "fixed")),
        Segment("Source RT poly(dT)", RT_EXAMPLE_TAIL),
        Segment("3′ anchor", anchor, placeholder=anchor == "V", inferred=anchor != "V"),
    ]


def first_rt_contact():
    """Conditional contact of the G-anchored primer species on the reporter tail."""
    scene = Scene()
    body = REPORTER_BEFORE_POLYA.replace("T", "U")
    scene.strand("reporter", [
        Segment("Reporter sequence before the contact", body[:-1], inferred=True),
        Segment("C anchor and A24 contact", body[-1] + "A" * len(RT_EXAMPLE_TAIL), inferred=True),
        Segment("Remaining poly(A)", "A" * (28 - len(RT_EXAMPLE_TAIL)), inferred=True),
    ], label="Representative ARC RNA 3′ region")
    scene.anneal("primer", example_cell_primer(anchor="G"), to="reporter",
                 pair=("3′ anchor", "C anchor and A24 contact"),
                 unpaired=("Source T7 and library handle", "Printed random window", "Printed example cell barcode"),
                 label="Compatible G member of the printed V-anchored primer")
    return scene


def compensation_contact():
    """Derive the local complement on first-strand DNA and the antisense IVT RNA."""
    scene = Scene()
    for label, sequence in (
        ("First-strand ARC cDNA", revcomp(COMPENSATION)),
        ("Antisense ARC IVT RNA", revcomp(COMPENSATION).replace("T", "U")),
    ):
        primer = Segment("Source compensation primer", COMPENSATION)
        target = Segment("Derived compensation footprint", sequence, inferred=True)
        scene.strand(label, [target], label=label)
        scene.anneal(f"{label} primer", [primer], to=label,
                     pair=(primer.name, target.name), label="Source Barcode Compensation Primer")
    return scene
@dataclass(frozen=True)
class Reporter:
    label3:str='OH'
    antibody_attached:bool=False
    capped5:bool=True
    rna_backbone_retained:bool=True
    def __post_init__(self):
        if self.label3 not in {'OH','source pCp-Azide','source pCp-linker-TCO','source antibody-linker conjugate','source reduced RNA-side linker'}:raise ValueError('Unknown source reporter stage')
        if not self.capped5 or not self.rna_backbone_retained:raise ValueError('Selected tag coupling/reduction preserves source RNA/cap, not a DNA or deleted-base substitute')
        if self.antibody_attached and self.label3!='source antibody-linker conjugate':raise ValueError('Antibody attachment requires source RNA-side covalent coupling')
    def pcp(self):
        if self.label3!='OH':raise ValueError('Source starts with reporter3primeOH')
        return replace(self,label3='source pCp-Azide')
    def tco(self):
        if self.label3!='source pCp-Azide':raise ValueError('Azide label precedes DBCO-PEG12-TCO')
        return replace(self,label3='source pCp-linker-TCO')
    def conjugate(self):
        if self.label3!='source pCp-linker-TCO':raise ValueError('TCO reporter precedes tetrazine-antibody coupling')
        return replace(self,label3='source antibody-linker conjugate',antibody_attached=True)
    def reduce(self):
        if not self.antibody_attached:raise ValueError('Selected antibody linker is already free/unassigned')
        return replace(self,label3='source reduced RNA-side linker',antibody_attached=False)
    def scene(self):
        sc=Scene();sc.strand('reporter',[Segment('unassembled5prime regions','[reporter5prime regions]',placeholder=True),
            Segment('reporter-template UMI','N'*15,'umi',placeholder=True,feature=feature('raid.arc_umi','umi','random',note='Source reporter-template identifier; IVT copies need not have distinct sequences')),
            Segment('antibody identity','N'*10,'cbc',placeholder=True,feature=feature('raid.antibody','feature_barcode','unknown')),
            Segment('identification marker',ARC_MARKER.replace('T','U')),Segment('unassembled extension','[extension]',placeholder=True),
            Segment('Known reporter end before poly(A)',REPORTER_BEFORE_POLYA.replace('T','U')),
            Segment('polyA tail','A'*28)],mod5='source cap',mod3=self.label3,label='RNA reporter; pCp/linker chemistry is a separate typed annotation, not an extra DNA sequence guess')
        return sc

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    reporter=g.input('reporter','Source IVT-produced capped polyA28 RNA reporter; DNA-template/IVT details upstream',K.MOLECULAR,primary=True,state=Reporter().scene(),chemical_state=Reporter())
    label_source = 'Published PMC6365588 Methods, RNA to antibody conjugation, JATS line 72'
    donor = Scene()
    donor.strand('pCp-Azide', [Segment('Source pCp-Azide', '[modified cytidyl donor]', placeholder=True)])
    pcp = g.input('pcp', 'pCp-Azide donor', K.MOLECULAR, state=donor, source=label_source)
    ligase = g.input('rna_ligase', 'Source T4 RNA ligase', K.CATALYST, source=label_source)
    atp = g.input('label_atp', 'Source ATP cofactor', K.CONDITION, source=label_source)
    conditions = g.input('label_conditions', 'T4 RNA ligase buffer, DMSO and RNasin Plus',
                         K.CONDITION, source=label_source)
    labeled_reporter = Reporter().pcp()
    azide = g.product('azide', 'RNA bearing a 3′ pCp-Azide label plus free labeling reagents',
                      K.MOLECULAR, state=labeled_reporter.scene(), chemical_state=labeled_reporter)
    g.react('label_azide', 'Attach pCp-Azide to the 3′ end of the RNA reporter', S.LIGATION,
            ((reporter,R.TEMPLATE),(pcp,R.STRUCTURAL),(atp,R.CONDITION),
             (ligase,R.CATALYST),(conditions,R.CONDITION)),(azide,),source=label_source,
            geometry=AdapterLigationGeometry.unavailable(
                'The source establishes the purified reporter and named pCp-Azide donor. '
                'Detailed cytidyl/linker bonds remain open.', reporter.state, pcp.state))
    clean=cleanup(g,'pcp_cleanup',azide,'Column-recovered RNA-Azide','MicroprepRNA column removes excess pCp-Azide')
    linker=g.input('dbco_tco','20fold molar DBCO-PEG12-TCO;roomtemperatureovernight',K.MOLECULAR)
    tco_condition=g.input('tco_condition','Roomtemperature overnight per source',K.CONDITION)
    rna_tco=g.product('rna_tco','RNA-TCO plus excess linker molecules',K.MOLECULAR,chemical_state=Reporter().pcp().tco())
    g.react('install_tco','Source azide/DBCO coupling installs TCO-bearing linker',S.CHEMICAL_CONVERSION,((clean,R.TEMPLATE),(linker,R.STRUCTURAL),(tco_condition,R.CONDITION)),(rna_tco,))
    clean=cleanup(g,'tco_cleanup',rna_tco,'Column-recovered RNA-TCO','MicroprepRNA purification;borate-buffered salinepH8.4')
    antibody=g.input('antibody_tz','Source antibody previously functionalized with NHS-SS-Tetrazine; upstream activation unassembled',K.MOLECULAR)
    conjugation_condition=g.input('conjugation_condition','Roomtemperature1h in source boratebufferpH8.4',K.CONDITION)
    arc=g.product('arc_mixture','Antibody-RNA conjugate class plus unreacted RNA/antibody fractions',K.MOLECULAR,chemical_state=Reporter().pcp().tco().conjugate())
    g.react('arc_coupling','Couple RNA-TCO to tetrazine-functionalized antibody',S.CHEMICAL_CONVERSION,((clean,R.TEMPLATE),(antibody,R.STRUCTURAL),(conjugation_condition,R.CONDITION)),(arc,))
    cells=g.input('cells','Keratinocyte suspension for fixed-cell source branch',K.BIOLOGICAL,primary=True)
    fix=g.input('fixatives','2.5mMDSP plus2.5mMSPDP;45min',K.CONDITION)
    fixed=g.product('fixed','Reversibly crosslinked cells with retained cellular material',K.MOLECULAR)
    g.react('fix','Source reducible cell fixation',S.CROSS_LINKING,((cells,R.TEMPLATE),(fix,R.CONDITION)),(fixed,))
    q=g.input('quench_buffer','100mMTris-HClpH7.5/150mMNaCl',K.CONDITION)
    quenched=g.product('quenched','Quenched fixed cells plus reagent species',K.MOLECULAR)
    g.react('quench','Quench fixation without assuming physical disposal',S.QUENCHING,((fixed,R.TEMPLATE),(q,R.CONDITION)),(quenched,))
    permeab=g.input('permeabilization','0.1%TritonX100/PFBB/tRNA/RNaseinhibitor source blocking buffer',K.CONDITION)
    accessible=g.product('permeabilized','Blocked/permeabilized fixed cells',K.MOLECULAR)
    g.react('permeabilize','Permit intracellular antibody access while retaining fixed-cell RNA',S.PERMEABILIZATION,((quenched,R.TEMPLATE),(permeab,R.CONDITION)),(accessible,))
    stained=g.product('stained','ARC-stained cells plus free ARC/RNA/reagent fractions',K.MOLECULAR,chemical_state=Reporter().pcp().tco().conjugate())
    g.react('stain','Stain fixed cells with the antibody–RNA conjugates',S.BINDING,((accessible,R.TEMPLATE),(arc,R.STRUCTURAL)),(stained,),changes_molecule=False)
    washed=cleanup(g,'cell_washes',stained,'Washed stained cells','Six gentle10ml washes;source0.1×PFBB/PBS')
    sorting_source = 'Published RAID Methods, single-cell library preparation, PMC6365588 line 90'
    sort = g.input('sorter', 'FACS single-cell collection into primer-preloaded 384-well plates',
                   K.SELECTION, source=sorting_source)
    oil = g.input('well_oil', '5 µL mineral oil overlay per original collection well',
                  K.CONDITION, source=sorting_source)
    well=g.product('well','One source collected-cell well; mineral oil remains until aqueous transfer',K.MOLECULAR)
    other=g.product('other_cells','Other source cells/collection fractions',K.MOLECULAR)
    g.react('sort', 'Physically collect cells into separate barcode wells', S.SELECTION,
            ((washed, R.TEMPLATE), (sort, R.SELECTION), (oil, R.CONDITION)),
            (well, other), source=sorting_source)
    g.declare_reviewed_scope((oil.id,), sorting_source)
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                             'Other wells and nonselected material have unassigned fates.'))
    release_source = 'Published RAID Detailed Protocol, reverse crosslinking and first-strand synthesis'
    dtt=g.input('dtt','Source DTT reducing reagent',K.MOLECULAR,source=release_source)
    release_heat=g.input('release_heat','Source 25 °C for 45 min, then 65 °C for 5 min',
                         K.CONDITION,source=release_source)
    released=g.product('released','Released endogenousRNA and reporterRNA with reduced RNA-side linker; reduced protein/fixative material remains',K.MOLECULAR,chemical_state={'reporter':Reporter().pcp().tco().conjugate().reduce(),'RNA_classes':'endogenous and synthetic RNA remain physically distinct'})
    g.react('release','Reduce source crosslinks and the disulfide-containing reporter connection',
            S.CHEMICAL_CONVERSION,((well,R.TEMPLATE),(dtt,R.STRUCTURAL),(release_heat,R.CONDITION)),
            (released,),source=release_source)
    g.declare_reviewed_scope((release_heat.id,), release_source)
    primer_source = ("Published Detailed Protocol p. 8 and Supplementary Table 1, Plate Specs, "
                     "Plate 1 A01 CelSeq-dTV1")
    primers = g.input('rt_primers', 'Published Plate 1 A01 CelSeq-dTV1 RT oligo',
                      K.OLIGO, state=Construct(example_cell_primer()), source=primer_source,
                      chemical_state={'published_stock': '384 distinct ordered RT oligos across four 96-well stock plates',
                                      'selected_stock_well': 'Plate 1 A01',
                                      'biological_well_assignment': 'open'})
    rt=g.input('rt','MaximaHminus source reverse transcriptase',K.CATALYST)
    first_strands = Scene()
    for product_name, template_class in (
        ('transcript cDNA', 'endogenous RNA-derived DNA'),
        ('reporter cDNA', 'reporter RNA-derived DNA'),
    ):
        regions = [Segment(template_class, 'X' * 16, placeholder=True)]
        if product_name == 'reporter cDNA':
            template = Reporter().scene().strands['reporter'].segs
            known_regions = tuple(part for part in template if part.feature or part.top == ARC_MARKER.replace('T','U'))
            regions = [*regions, *complement_segments(known_regions),
                       Segment('Unassigned copied reporter 5′ interval', 'XXX...XXX', placeholder=True)]
        first_strands.strand(product_name, [*primers.state.segments, *regions],
                             label='INFERRED — representative ' + product_name)
    first_strands.strand('parental RNA', [
        Segment('uncleaved templates', '[original transcript and reporter RNA classes]', placeholder=True),
    ])
    cdna=g.product('firststrand','Gene and reporter cDNA plus original RNA',
                   K.MOLECULAR,state=first_strands,inferred=True)
    g.react('first_rt','Reverse-transcribe mRNA and reporter RNA with the cell-barcoded poly(dT) primer',S.REVERSE_TRANSCRIPTION,((released,R.TEMPLATE),(primers,R.STRUCTURAL),(rt,R.CATALYST)),(cdna,))
    comp=g.input('compensation','Printed barcode-compensation primer',K.OLIGO,state=Construct([Segment('compensation',COMPENSATION)]))
    prepared=g.product('prepared','First-strand reaction with compensation primer added/annealed; exact substrate geometry unassembled',K.MOLECULAR,state=cdna.state)
    comp_program=g.input('compensation_program','85 °C for 5 min, then cooling in 5 °C steps every 30 s to 10 °C',K.CONDITION)
    g.react('compensation_step','Add the Barcode Compensation Primer to the first-strand reaction',S.HYBRIDIZATION,((cdna,R.TEMPLATE),(comp,R.STRUCTURAL),(comp_program,R.CONDITION)),(prepared,))
    others=g.input('other_wells','Other source first-strand wells to pool; distinct well identities',K.MOLECULAR)
    pooled=g.product('pooled','Pooled first-strand preparations with mineral oil and all reaction species',K.MOLECULAR,state=prepared.state)
    g.react('pool','Pool source wells after first-strand identity introduction',S.POOL,((prepared,R.TEMPLATE),(others,R.TEMPLATE)),(pooled,))
    aqueous=cleanup(g,'oil_separation',pooled,'Recovered lower aqueous first-strand preparation','Remove upper mineral-oil phase;transfer lower aqueous phase',state=pooled.state)
    exo=g.input('exoi','Exonuclease I',K.CATALYST)
    exo_program=g.input('exoi_program','37 °C for 20 min',K.CONDITION)
    digested=g.product('exoi_products','ExoI-treated first strands plus DNA-digestion products; no removal by digestion alone',K.MOLECULAR,state=aqueous.state)
    g.react('digest_primers','Digest leftover single-stranded primers with Exonuclease I',S.DIGESTION,((aqueous,R.TEMPLATE),(exo,R.CATALYST),(exo_program,R.CONDITION)),(digested,))
    first=cleanup(g,'firststrand_clean',digested,'Recover first-strand cDNA on beads','AMPure/PEGNaCl bead cleanup and ethanol washes',state=aqueous.state)
    pol=g.input('second_pol','DNA polymerase I',K.CATALYST)
    ligase=g.input('second_ligase','DNA ligase',K.CATALYST)
    rnase=g.input('second_rnaseh','RNase H',K.CATALYST)
    nts=g.input('second_dntp','dNTPs',K.MOLECULAR)
    buffer=g.input('second_buffer','Second Strand Buffer',K.CONDITION)
    selected_reporter = first.state.strands['reporter cDNA'].segs
    duplex=g.product('second_duplex','Second-strand DNA products and reaction companions',K.MOLECULAR,
                     state=Scene.duplex(selected_reporter, label='INFERRED — representative reporter cDNA duplex'))
    g.react('second_strand','INFERRED — make second-strand cDNA in the reported enzyme mix',
            S.EXTENSION,((first,R.TEMPLATE),(pol,R.CATALYST),(ligase,R.CATALYST),
                         (rnase,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION)),(duplex,))
    purified=cleanup(g,'second_cleanup',duplex,'Recovered second-strand preparation',
                     'AMPure XP cleanup and resuspension in 6.5 µl water',state=duplex.state)
    used=aliquot(g,'ivt_input',purified,'Collect recovered DNA for IVT')
    t7=g.input('ivt_t7','Ambion MEGAscript T7 enzyme',K.CATALYST)
    mix=g.input('ivt_mix','MEGAscript nucleotide and buffer mixture; the source table prints TTP',K.MOLECULAR)
    inhibitor=g.input('ivt_inhibitor','RNAsin plus',K.CONDITION)
    copied_regions = [part for part in selected_reporter if part.feature or part.top == revcomp(ARC_MARKER)]
    rna_intervals = tuple(replace(part, top=part.top.replace('T', 'U')) for part in copied_regions)
    amplified_view = Scene()
    amplified_view.strand('copied reporter RNA', rna_intervals,
                          label='Selected amplified reporter RNA interval', mod5='Start unresolved')
    amplified_view.strand('transcript RNA',
                          [Segment('Amplified endogenous RNA', '[transcript-derived RNA]', placeholder=True)])
    amplified_view.strand('DNA template surviving IVT',
                          [Segment('DNA template region', '[original DNA template]', placeholder=True)])
    rna=g.product('amplified_rna','Amplified RNA with DNA template and reaction companions',
                  K.MOLECULAR,state=amplified_view)
    g.react('ivt','Transcribe amplified RNA from the recovered cDNA',S.TRANSCRIPTION,
            ((used,R.TEMPLATE),(t7,R.CATALYST),(mix,R.STRUCTURAL),(inhibitor,R.CONDITION)),(rna,))
    exoi=g.input('ivt_exoi','Exonuclease I for the IVT workup',K.CATALYST)
    rsap=g.input('ivt_rsap','rSAP for the IVT workup',K.CATALYST)
    treated=g.product('ivt_treated','Enzyme-treated RNA preparation before cleanup',
                      K.MOLECULAR,state=rna.state)
    g.react('ivt_treatment','Treat amplified RNA preparation with Exonuclease I and rSAP',
            S.DIGESTION,((rna,R.TEMPLATE),(exoi,R.CATALYST),(rsap,R.CATALYST)),(treated,))
    recovered_rna = Scene()
    recovered_rna.strand('recovered reporter RNA', rna_intervals,
                         label='Selected reporter RNA interval in the recovered stock')
    recovered_rna.strand('recovered transcript RNA', amplified_view.strands['transcript RNA'].segs)
    cleaned=cleanup(g,'ivt_cleanup',treated,'Recovered amplified RNA',
                    'AMPure cleanup and resuspension in 12 µl water',state=recovered_rna)
    selected = aliquot(g, 'library_rt_input', cleaned, 'Collect amplified RNA for library RT',
                       store_remainder=True)
    primer_mix = g.input('library_rt_mix', 'Reported mixed library RT primer stock', K.MOLECULAR)
    compensation = g.product('library_compensation', 'Barcode Compensation Primer',
                             K.OLIGO, state=Construct([Segment('compensation', COMPENSATION)]))
    fwd = Segment('Forward preamplification primer', 'CACGACGCTCTTCCGATCT')
    random = g.product('library_random_octamer', 'Forward-handle random octamer pool', K.OLIGO,
                       state=Construct([fwd, Segment('Random priming octamer', 'N' * 8,
                                                     placeholder=True)]))
    g.react('library_rt_components', 'Identify the two oligo classes in the same RT primer mix',
            S.GENERIC, ((primer_mix, R.TEMPLATE),), (compensation, random), changes_molecule=False)
    enzyme = g.input('library_maxima', 'Maxima reverse transcriptase', K.CATALYST)
    dntp = g.input('library_dntp', 'Library RT dNTPs', K.MOLECULAR)
    rt_condition = g.input('library_rt_condition', 'First Strand Buffer and RNasin', K.CONDITION)
    rt_view = Scene()
    rt_view.strand('mRNA cDNA', [*random.state.segments,
                                Segment('Copied mRNA interval', '[mRNA copy]', placeholder=True)],
                   label='Representative random-octamer-primed mRNA copy')
    rt_view.strand('reporter cDNA', [*compensation.state.segments,
                                    Segment('Copied reporter interval', '[reporter copy]', placeholder=True)],
                   label='Representative compensation-primer reporter copy')
    rt_view.strand('retained RNA', [
        Segment('Original RNA template populations', '[mRNA and reporter RNA]', placeholder=True),
    ], label='Original RNA remains in the first-strand mixture')
    copied = g.product('library_first_strand', 'Library RT mixture with distinct cDNAs and RNA companions',
                       K.MOLECULAR, state=rt_view)
    g.react('library_rt', 'Copy amplified RNA with the mixed primer stock',
            S.REVERSE_TRANSCRIPTION, ((selected, R.TEMPLATE), (compensation, R.STRUCTURAL),
                                      (random, R.STRUCTURAL), (dntp, R.STRUCTURAL),
                                      (enzyme, R.CATALYST), (rt_condition, R.CONDITION)), (copied,))
    preamp_source = ('RAID Methods and Supplementary library preparation, Library Pre-amplification; '
                     'Agilent Herculase II 600675-12 Rev. J0 Materials Provided and PCR protocol')
    prepared_mix = g.input('preamp_mix', 'Prepared preamplification PCR mix added to the RT mixture',
                           K.MOLECULAR, source=preamp_source)
    forward = g.product('preamp_forward', fwd.name, K.OLIGO, state=Construct([fwd]))
    reverse = g.product('preamp_reverse', 'Reverse preamplification primer', K.OLIGO,
                        state=Construct([Segment('Reverse preamplification primer',
                                                 'GTTCAGACGTGTGCTCTTCCGATC')]))
    polymerase = g.product('preamp_herculase', 'Herculase II polymerase in this mix', K.CATALYST)
    preamp_nt = g.product('preamp_nucleotides', 'dNTPs in this mix', K.MOLECULAR)
    preamp_buffer = g.product('preamp_buffer', 'Herculase II buffer in this mix', K.CONDITION)
    preamp_water = g.product('preamp_water', 'Ultra-pure water in this mix', K.CONDITION)
    g.react('preamp_mix_inventory', 'Identify co-present components of the prepared PCR mix',
            S.GENERIC, ((prepared_mix, R.TEMPLATE),),
            (forward, reverse, polymerase, preamp_nt, preamp_buffer, preamp_water),
            changes_molecule=False)
    g.declare_reviewed_scope(('preamp_mix', 'preamp_mix_inventory'), preamp_source)
    insert = library_insert()
    preamp_example = Construct([
        replace(fwd, inferred=True),
        *insert,
        Segment('copied reverse preamplification primer', revcomp(reverse.state.top()), inferred=True),
    ], name='Conditional preamplification duplex')
    products = g.product('preamp_products', 'Library preamplification products and reaction companions',
                         K.MOLECULAR, state=preamp_example)
    g.react('library_preamp', 'INFERRED — selected product of the 12-cycle preamplification', S.PCR,
            ((copied, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST), (preamp_nt,R.STRUCTURAL), (preamp_buffer,R.CONDITION),
             (preamp_water,R.CONDITION)),
            (products,), source=preamp_source,
            geometry=PCRGeometry.unavailable(
                copied.state,
                reason='The primer orders are reported, but the complete occupied precursor '
                       'and products for the mixed library RT are unresolved.'))
    finish_library(g, products, forward.state.top(), reverse.state.top(), insert)
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    g.declare_reviewed_scope((
        'second_buffer','second_cleanup','second_cleanup_selection','second_dntp',
        'second_ligase','second_pol','second_rnaseh','second_strand','ivt','ivt_cleanup',
        'ivt_cleanup_selection','ivt_exoi','ivt_inhibitor','ivt_input','ivt_mix',
        'ivt_rsap','ivt_t7','ivt_treatment','library_dntp','library_maxima',
        'library_preamp','library_rt','library_rt_components','library_rt_condition',
        'library_rt_input','library_rt_mix','preamp_forward','preamp_herculase','preamp_reverse',
    ), SOURCE)
    g.add_source_item(SourceItem('unassembled_source','Remaining source library/input chemistry and full strand/read assembly',LIMIT))
    # 2026-12-20 review: the published SI Detailed Protocol pp. 8–12 supplies every step from
    # the cell primer through indexing PCR, and Supplementary Table 1 is the published cell
    # primer list that the SI calls "file F5". Cited ref. 13 (ID-seq, PMC6008431 Methods)
    # contains no second-strand or IVT procedure and itself defers to CEL-seq2; the RAID SI
    # gives those steps explicitly, so no step is inherited from a predecessor. TruSeq
    # library and sequencing primers are standard vendor chemistry (2026-12-20 rule).
    g.cover_source_item(SourceCoverage(
        'unassembled_source', 'modelled', 'loaded_library',
        'Published Methods and SI pp. 8–12 are modelled from cell-primer RT through the indexed '
        'library. The two printed conflicts (Read 2 cycles; IVT TTP) are declared discrepancies.'))
    g.annotate(SourceDiscrepancy(
        'loaded_library', 'Read 2 length versus the printed RT primer',
        (SourceClaim('Published Methods (PMC6365588), library preparation paragraph',
                     '63 bases for Read 1, 14 bases for Read 2 and 6 bases for the index.'),
         SourceClaim('Published Supplementary Table 1 Plate Specs and SI Detailed Protocol p. 8',
                     'Every RT primer carries an eight-base random window followed by an '
                     'eight-base cell barcode: 16 positions after the Read 2 primer site.')),
        'The read table keeps the printed 14-base Read 2. On the drawn library it covers the '
        'eight-base random window and the first six cell-barcode bases.',
        'The cited ID-seq predecessor (PMC6008431 Methods) used an eight-base window with a '
        'six-base barcode, which fits a 14-base Read 2 exactly. Six-base prefixes of the 384 published '
        'RAID barcodes are not all distinct (380 distinct prefixes). The ENA run SRR7357194 '
        'reports 79 bases per paired spot on aggregate, which equals 63 + 16.',
        'Per-read lengths in the deposit were not examined; no reads were sampled.'))
    g.annotate(SourceDiscrepancy(
        'ivt', 'IVT nucleotide printed as TTP',
        (SourceClaim('Published SI Detailed Protocol, IVT using Ambion T7 MEGAscript kit',
                     'The IVT Reaction Mix lists ATP, TTP, CTP and GTP.'),
         SourceClaim('Published Methods (second strand synthesis and in vitro transcription) '
                     'and the same SI step heading',
                     'The step is T7 in vitro transcription that produces amplified RNA.')),
        'The amplified RNA is drawn with uracil, as made from the kit UTP.',
        'T7 RNA polymerase incorporates ribonucleotides, so RNA synthesis needs UTP; '
        'thymidine triphosphate is not a substrate for RNA synthesis.',
        'The printed label is treated as a typographical substitution; the study stock is not '
        'otherwise identified.'))
    return g


def library_insert():
    """Representative copied interval between the two preamplification handles.

    Library RT primes the antisense amplified RNA with the forward-handle octamer, so the
    copied strand carries the octamer, the sense transcript, the A24 copy of the RT poly(dT),
    then the reverse complements of the cell barcode and random window, and the final T of
    the RT handle before the reverse preamplification primer site. The A01 example barcode
    stands for the 384 published Plate Specs members.
    """
    return [
        Segment('Random priming octamer copy', 'N' * 8, placeholder=True, inferred=True),
        Segment('Copied transcript or ARC reporter interval', 'X' * 20, placeholder=True),
        Segment('Copied poly(dT) tract', 'A' * len(RT_EXAMPLE_TAIL), inferred=True),
        Segment('A01 example cell barcode copy', revcomp(RT_EXAMPLE_CELL_CODE), inferred=True,
                feature=feature('raid.cell_barcode', 'cell_barcode', 'whitelist',
                                whitelist='Published Supplementary Table 1 Plate Specs (384 members)')),
        Segment('Random window copy', 'N' * 8, placeholder=True, inferred=True,
                feature=feature('raid.cell_rt_umi', 'umi', 'random')),
        Segment('Copied RT handle base', 'A', inferred=True),
    ]


SEQUENCING_PRIMERS = (
    sp.SeqPrimer('Read 1', 'TruSeq Read 1 sequencing primer', il.TRUSEQ_READ1),
    sp.SeqPrimer('Read 2', 'TruSeq Read 2 sequencing primer', il.TRUSEQ_READ2),
    sp.SeqPrimer('Index 1 (i7)', 'TruSeq i7 index sequencing primer', il.INDEX1_PRIMER),
)


def finish_library(g, products, preamp_forward, preamp_reverse, insert):
    preamp_exo = g.input('preamp_exoi', '0.5 µL Exonuclease I after preamplification', K.CATALYST)
    treated = g.product('preamp_treated', 'Preamplified products with primer-digestion products',
                        K.MOLECULAR, state=products.state)
    g.react('preamp_digest', 'Treat the preamplification with Exonuclease I', S.DIGESTION,
            ((products,R.TEMPLATE),(preamp_exo,R.CATALYST)),(treated,))
    template = cleanup(g,'preamp_cleanup',treated,'Recover the preamplified library',
                       '26 µL AMPure XP and two 80% ethanol washes', state=treated.state)

    index_source = "Published RAID Detailed Protocol MOESM1 pp. 11–12, Library Prep PCR"
    program = g.input('index_program', 'Six indexing cycles with 60 °C annealing',
                      K.CONDITION, source=index_source)
    g.declare_reviewed_scope((program.id,), index_source)
    stock = g.input('index_mix','One 9 µL library PCR mix',K.MOLECULAR)
    forward = g.product('index_forward','Forward library primer from the PCR mix',K.OLIGO,
                        state=Construct([Segment('forward library primer',il.TRUSEQ_P5_FULL)]))
    index_enzyme = g.product('index_herculase','Herculase II from the PCR mix',K.CATALYST)
    index_dntp = g.product('index_dntp','dNTPs from the PCR mix',K.MOLECULAR)
    index_conditions = g.product('index_conditions','Herculase II buffer and water from the PCR mix',K.CONDITION)
    g.react('index_mix_inventory','Identify co-present library PCR mix components',S.GENERIC,
            ((stock,R.TEMPLATE),),(forward,index_enzyme,index_dntp,index_conditions),
            changes_molecule=False)
    reverse = g.input('index_reverse','Source reverse library primer with variable six-base index',
                      K.OLIGO,state=Construct([
        Segment('P7',il.P7),
        Segment('variable Illumina index','N' * 6,placeholder=True,
                feature=feature('raid.index','sample_index','unknown')),
        Segment('reverse library primer tail',il.TRUSEQ_READ2[:-1]),
    ]))
    contact = PCRGeometry.single_contact(
        template.state, PCRPrimer('forward library primer', forward.state.top(), len(preamp_forward)),
        strand='bottom',
        statement='The forward library primer lands on the retained preamplification duplex. '
                  'This regional product is inferred, and native mixture composition is unresolved.')
    reverse_contact = PCRGeometry.single_contact(
        template.state, PCRPrimer('reverse indexing primer', reverse.state.top(), len(preamp_reverse)),
        strand='top', statement='The printed indexing primer can pair on the inferred opposite '
                                'preamp end. The sample-specific index remains unassigned.')
    g.annotate(DetailView(template.id, 'INFERRED — reciprocal indexing contact',
                          reverse_contact.statement, state=reverse_contact.rows()))
    library_top = [
        replace(forward.state.segments[0], inferred=True),
        *insert,
        *[replace(s,inferred=True) for s in complement_segments(reverse.state.segments)],
    ]
    indexed_view = Scene.duplex(library_top, label='Conditional indexed library')
    indexed = g.product('indexed_products','Indexed library products and reaction companions',
                        K.MOLECULAR,state=indexed_view)
    g.react('index_pcr','INFERRED — selected product of the six-cycle indexing PCR',S.PCR,
            ((template,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),
             (index_enzyme,R.CATALYST),(index_dntp,R.STRUCTURAL),(index_conditions,R.CONDITION),
             (program,R.CONDITION)),(indexed,), source=index_source,
            geometry=contact)

    index_exo = g.input('index_exoi','0.5 µL Exonuclease I after indexing PCR',K.CATALYST)
    final_digest = g.product('index_treated','Indexed DNA with primer-digestion products',
                             K.MOLECULAR,state=indexed.state)
    g.react('index_digest','Treat indexed DNA with Exonuclease I',S.DIGESTION,
            ((indexed,R.TEMPLATE),(index_exo,R.CATALYST)),(final_digest,))
    clean = cleanup(g,'index_cleanup',final_digest,'Recover the indexed library',
                    '20.5 µL AMPure XP and source ethanol washes',state=final_digest.state)
    library = g.product('library_for_sequencing', 'Recovered production library', K.LIBRARY,
                        state=clean.state)
    assays = (
        ('qubit', 'Qubit', 'DNA concentration result'),
        ('bioanalyzer', 'Bioanalyzer', 'Library fragment-size profile'),
    )
    aliquots = tuple(g.product(key+'_aliquot', name+' analytical allocation; volume unassigned', K.QC)
                     for key, name, _ in assays)
    g.react('library_qc_allocation', 'Allocate DNA for two quality assessments and sequencing',
            S.SPLIT, ((clean, R.TEMPLATE),), (*aliquots, library))
    for (key, name, output), aliquot in zip(assays, aliquots):
        instrument = g.input(key+'_instrument', name, K.CONDITION)
        result = g.product(key+'_result', output, K.QC)
        g.react(key+'_measure', 'Assess the analytical aliquot using '+name, S.GENERIC,
                ((aliquot, R.TEMPLATE), (instrument, R.CONDITION)), (result,),
                changes_molecule=False, source=SOURCE)
        g.mark_terminal(Terminal(result.id, Disposition.QC, 'Analytical material stays separate from the production library.'))
        g.declare_reviewed_scope((instrument.id, key+'_measure'), SOURCE)
    instrument = g.input('nextseq_500', 'Illumina NextSeq 500', K.CONDITION, source=SOURCE)
    loaded = g.product('loaded_library', 'Indexed production library assigned to the reported run',
                       K.LIBRARY, state=library.state)
    g.react('load_library', 'Load the indexed production library for sequencing', S.GENERIC,
            ((library, R.TEMPLATE), (instrument, R.CONDITION)), (loaded,),
            changes_molecule=False, source=SOURCE)
    g.declare_reviewed_scope((instrument.id, 'load_library', loaded.id), SOURCE)
    g.sequence(loaded,SequencingPlan(
        library=Construct(library_top, name='INFERRED — representative indexed RAID library'),
        primers=SEQUENCING_PRIMERS,
        acquired_roles=('Read 1','Read 2','Index 1 (i7)'),
        read_lengths={'Read 1':63,'Read 2':14,'Index 1 (i7)':6},
        read_uses={'Read 1': 'include', 'Read 2': 'extract', 'Index 1 (i7)': 'demultiplex'},
        limitation='Published preparation and acquisition Methods specify the instrument roles. '
                   'After bcl2fastq demultiplexing, the authors swap the acquired Read 1 and '
                   'Read 2 names to run the CEL-seq2 transcriptome pipeline. The separate '
                   'ARC analysis identifies its reporter within the acquired insert read '
                   'and counts the reporter UMI by cell. The native occupied primer sites '
                   'and exact cell-barcode and UMI cycle spans remain open.'))
    g.declare_reviewed_scope((
        'preamp_exoi','preamp_digest','preamp_cleanup_selection','preamp_cleanup',
        'index_mix','index_mix_inventory','index_reverse','index_pcr','index_exoi',
        'index_digest','index_cleanup_selection','index_cleanup','library_qc_allocation',
        'library_for_sequencing',
    ), SOURCE)

def detail():
    return (
        info("The printed primer carries an eight-base random window and eight-base cell barcode. "
             "The main article reports 14 Read 2 cycles. Physical read coverage remains unresolved.")
        + panel(Reporter().scene().rows(), caption="Capped RNA reporter and poly(A) tail")
        + panel(first_rt_contact().rows(), caption="INFERRED — anchored RT contact on the ARC reporter")
        + panel(compensation_contact().rows(), caption="INFERRED — local Barcode Compensation Primer contacts")
    )
def source_checks(c,g):
    p=Reporter().pcp().tco().conjugate();q=p.reduce()
    c('Reduction releases reporter without deleting RNA/cap',(p.antibody_attached,q.antibody_attached,q.rna_backbone_retained,q.capped5),(True,False,True,True))
    c("Reporter UMI and antibody barcode have different structured roles",tuple(s.feature.role for s in Reporter().scene().strands['reporter'].segs if s.feature),('umi','feature_barcode'))
    c('Transcribed reporter marker is RNA, not DNA/readout spelling',next(s.top for s in Reporter().scene().strands['reporter'].segs if s.name=='identification marker'),'AUCAGUCAACAG')
    c('ExoI products reach actual bead cleanup',g.steps['firststrand_clean'].inputs[0].material,'exoi_products')
    amplified = g.materials['amplified_rna'].state
    c('IVT retains the antisense marker with physical uracil and a separate DNA template',
      (any(part.top == revcomp(ARC_MARKER).replace('T', 'U')
           for part in amplified.strands['copied reporter RNA'].segs),
       'DNA template surviving IVT' in amplified.strands), (True, True))

REVIEWED=('reporter', 'pcp', 'label_atp', 'label_conditions', 'rna_ligase', 'azide', 'pcp_cleanup_selection', 'pcp_cleanup_kept', 'pcp_cleanup_waste', 'dbco_tco', 'tco_condition', 'rna_tco', 'tco_cleanup_selection', 'tco_cleanup_kept', 'tco_cleanup_waste', 'antibody_tz', 'conjugation_condition', 'arc_mixture', 'cells', 'fixatives', 'fixed', 'quench_buffer', 'quenched', 'permeabilization', 'permeabilized', 'stained', 'cell_washes_selection', 'cell_washes_kept', 'cell_washes_waste', 'sorter', 'well', 'other_cells', 'dtt', 'released', 'rt_primers', 'rt', 'firststrand', 'compensation', 'prepared', 'other_wells', 'pooled', 'oil_separation_selection', 'oil_separation_kept', 'oil_separation_waste', 'exoi', 'exoi_program', 'compensation_program', 'exoi_products', 'firststrand_clean_selection', 'firststrand_clean_kept', 'firststrand_clean_waste', 'label_azide', 'pcp_cleanup', 'install_tco', 'tco_cleanup', 'arc_coupling', 'fix', 'quench', 'permeabilize', 'stain', 'cell_washes', 'sort', 'release', 'first_rt', 'compensation_step', 'pool', 'oil_separation', 'digest_primers', 'firststrand_clean')
