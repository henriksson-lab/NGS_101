"""mim-tRNAseq owns primer-dependent TGIRT, chemical ends and ss-circle input."""
from copy import deepcopy
import seqprimers as sp
from chemdraw import Construct,Scene,Segment,feature,revcomp
from circular import circularize_ssdna,CircularizationGeometry
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import molecule,role
from protocol_graph import DetailView, InputRole,MaterialKind,ProtocolGraph,SequencingPlan,StepKind,Disposition,Terminal
SOURCE_OLIGO_EXCEPTIONS={"adapter_precursor":"Published TableS4 and Methods394–400 write terminal /ddC/. The source scraper strips that modification without adding its physical C base, while this state correctly retains terminal dideoxy-C as a nucleotide. Local selftest directly verifies the complete source-written adapter including /ddC/ against original TableS4; no altered sequence is substituted."}
TITLE='mim-tRNAseq — modification-induced misincorporation tRNA sequencing'
DOI='10.1016/j.molcel.2021.01.028'
SOURCE='Behrens et al., Molecular Cell(2021), <a href="https://doi.org/10.1016/j.molcel.2021.01.028">doi:10.1016/j.molcel.2021.01.028</a>; published Methods and TableS4.'
NOTES='01_mim_trnaseq.html'
SUMMARY = ("The view starts with purified adapter-ligated tRNA. Earlier ligation joins the "
           "sample-identifying I1 adapter to the tRNA 3′ end. Primer-dependent TGIRT copies that "
           "adapter together with the tRNA before single-strand cDNA circularization.")
CAVEAT='Selected route is primer-dependent TGIRT42°C16h after representative I1 adapter ligation; I2–I4 are source alternatives. The tRNA input includes source CC/CCA synthetic standards as independent RNA species. Template-switching/high-salt/short-RT comparators and charging oxidation/β-elimination are not substituted. ddC is a physical terminal nucleotide; iSp18 is a nonnucleotide spacer retained in physical cDNA/circles. The first-copy view follows the DNA tract that reaches the reverse-primer region without crossing iSp18. The indexed reverse copy is then drawn on this local template. The completed copy is the drawn library.'
ADAPTER_BASES='GATATCGTCAAGATCGGAAGAGCACACGTCTGAA'
RT_LEFT='AGATCGGAAGAGCGTCGTGTAGGGAAAGAG'
RT_BIND='GTGACTGGAGTTCAGACGTGTGCTC'
MIM_FORWARD='AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC'
MIM_REVERSE='CAAGCAGAAGACGGCATACGAGAT'+'N'*6+'GTGACTGGAGTTCAGACGTGTG'
BARCODE=feature('mim_adapter_barcode','sample_index','whitelist',whitelist='mim-tRNAseq published I1–I4 first10nt')
INDEX=feature('mim_pcr_index','sample_index','unknown')

def adapter_parts():
    return [Segment('I1 demultiplexing prefix',ADAPTER_BASES[:10],'cbc',feature=BARCODE),Segment('adapter remainder',ADAPTER_BASES[10:]),Segment('terminal ddC nucleotide','C',note='3′dideoxy chain terminator')]

def rt_parts():
    return [Segment('circularization bias-mitigation RN','RN',placeholder=True,length_bp=2,note='DNA IUPAC R=A/G and N; not a molecular identifier'),Segment('RT left PCR handle',RT_LEFT),role('non-nucleotide iSp18; not18bases'),Segment('RT annealing/right handle',RT_BIND)]

def _single(label,parts,**kw):
    sc=Scene();sc.strand('strand',parts,label=label,**kw);return sc

# Compute only the source-compatible local primer/adapter relation. The ddC
# beyond this binding region is retained in the physical adapter, not copied.
_BIND=max(n for n in range(1,min(len(RT_BIND),len(ADAPTER_BASES))+1) if revcomp(RT_BIND[-n:])==ADAPTER_BASES[-n:])
CDNA=Construct([*rt_parts(),Segment('copied adapter between RT site and barcode',revcomp(ADAPTER_BASES[10:-_BIND])),Segment('copied I1 demultiplexing prefix',revcomp(ADAPTER_BASES[:10]),'cbc',feature=BARCODE),role('full-length tRNA cDNA; modifications recorded as substitutions')],name='mim physical single-strand cDNA')
CLOSED=circularize_ssdna(CDNA,five_prime_phosphate=True)
class CircleScene(Scene):
    """Retain the closed single-strand topology and physical spacer."""
    def __init__(self):
        super().__init__();self.strand('ss circle',list(CDNA),label='actual single-strand circle; iSp18 retained')
    def rows(self):return CLOSED.rows('covalently closed ss cDNA; physical iSp18 retained')

def first_copy_reference(circle=CLOSED):
    """The uninterrupted DNA tract of the native circle, starting after iSp18."""
    parts=list(circle.linear)
    spacer=next(i for i,part in enumerate(parts) if part.name.startswith('non-nucleotide iSp18'))
    return Construct([*parts[spacer+1:],*parts[:spacer]],
                     name='Circle copy path bounded by the iSp18 spacer')


# Bases of the TruSeq Read 1 site beyond the forward primer, copied from the RT-left handle.
_R1_TAIL = revcomp(RT_LEFT)[max(n for n in range(1, len(RT_LEFT)) if MIM_FORWARD.endswith(revcomp(RT_LEFT)[:n])):]
FINAL_LIBRARY = Construct([
    Segment('source forward-primer end', MIM_FORWARD, 'p5'),
    Segment('copied end of TruSeq Read 1 site', _R1_TAIL, 'r1'),
    Segment('RN-derived bases (trimmed with -u 2)', 'NN', placeholder=True, length_bp=2),
    role('tRNA sequence, sense, ending in the 3′ CCA'),
    Segment('retained I1 adapter barcode', ADAPTER_BASES[:10], 'cbc', feature=BARCODE),
    Segment('copied adapter before the RT-primer site', ADAPTER_BASES[10:-_BIND]),
    Segment('copied RT right handle (TruSeq index-read site)', revcomp(RT_BIND), 'r2'),
    Segment('indexed-primer index complement', 'N'*6, placeholder=True, length_bp=6, feature=INDEX),
    Segment('source P7-primer end complement', revcomp(MIM_REVERSE[:24]), 'p7'),
], name='mim-tRNAseq library (representative I1 adapter)')
# Standard Illumina primers (2026-12-20 vendor rule). The source states only "150 cycles on
# an Illumina NextSeq"; its single-file processing (cutadapt -a on the 3' adapter barcode,
# then -u 2 on the 5' RN bases) fits Read 1 from the TruSeq Read 1 site, read into the tRNA.
SEQ_PRIMERS=(sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
_problems = sp.verify(FINAL_LIBRARY, SEQ_PRIMERS, required_roles=tuple(p.role for p in SEQ_PRIMERS))
if _problems:
    raise ValueError("; ".join(_problems))
READ_LENGTHS=None
FINAL_CAPTION=('Representative I1 library from the PCR primers, copied RT-primer handles and ligation adapter. '
               'Standard TruSeq Read 1, Index 1 and Read 2 primers land on it (inferred contacts); '
               'the source reports 150 NextSeq cycles without a read or index allocation.')
SEQUENCING_INTRO=('Source sequences 150 cycles on NextSeq. Read 1 from the TruSeq Read 1 site is inferred '
                  'from the single-file processing; the paper does not state the cycle split, an index read or Read 2.')
SEQUENCING_ENDING=SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE='The paper does not allocate the 150 reported cycles to Read 1, index or Read 2 cycles.'

READ_SPECS = (
    sp.read_spec("Read 1", None,
                 "Two RN-derived bases, then tRNA sequence with modification-dependent substitutions; "
                 "short inserts read on into the 10-base ligation-adapter barcode that identifies the sample.",
                 "extract_then_include"),
)
READ_SPECS_NOTE = ("The source reports 150 NextSeq cycles without stating how they are allocated "
                   "to reads and indexes. Cutadapt demultiplexes one read file on the first 10 bases "
                   "of the 3′ ligation adapters and then trims the two leading RN bases, as expected for "
                   "Read 1 from the TruSeq Read 1 site.")

def oligos():
    return ('I1 ordered precursor:5′-p'+ADAPTER_BASES+'/ddC/-3′ (Mth preadenylation precedes RNA ligation)',
        'Primer-dependent RT:5′-pRN'+RT_LEFT+'/iSp18/'+RT_BIND+'-3′',
        'Forward:5′-'+MIM_FORWARD[:-1]+'*C-3′',
        'Indexed reverse:5′-'+MIM_REVERSE[:-1]+'*G-3′')

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    trna=g.input('native_trna','Gel-purified tRNA pool with CC/CCA synthetic standards, deacylated and T4 PNK-treated',MaterialKind.BIOLOGICAL,state=_single('native modified tRNA',[role('mature tRNA; sequence/CCA heterogeneity unassigned')],mod3='OH'),primary=True)
    adapter=g.input('adapter_precursor','ordered5′phosphorylated I1/ddC adapter',MaterialKind.ADAPTER,state=_single('I1 ordered precursor',adapter_parts(),mod5='P',mod3='ddC'),source='Published Methods394–400 and TableS4')
    mth=g.input('mth','Mth RNA ligase adapter preadenylation',MaterialKind.CATALYST)
    activated=g.product('activated_adapter','preadenylated I1/ddC adapter',MaterialKind.ADAPTER,state=_single('ligation-ready I1',adapter_parts(),mod5='App',mod3='ddC'))
    g.react('preadenylate','Preadenylate ordered5′P adapter before ligation',StepKind.CHEMICAL_CONVERSION,((adapter,InputRole.TEMPLATE),(mth,InputRole.CATALYST)),(activated,))
    ligase=g.input('adapter_ligase','T4 RNA ligase 2 truncated KQ',MaterialKind.CATALYST)
    ligation_cond=g.input('adapter_ligation_condition','200 U ligase, 3 h at 25 °C, 25% PEG 8000, 4:1 adapter:tRNA',MaterialKind.CONDITION)
    target = trna.state.strands['strand']
    donor = activated.state.strands['strand']
    sealed = _single('adapter-ligated tRNA', [*target.segs, *donor.segs], mod3=donor.mod3)
    sealed.junction('strand', target.segs[-1].name, donor.segs[0].name)
    adapted=g.product('adapted_trna','I1-adapter-ligated tRNA',MaterialKind.MOLECULAR,state=sealed)
    ast=deepcopy(activated.state);ast.ligation_end('strand','I1 demultiplexing prefix',kind='single-strand',polarity='5-prime',owner='adapter',text='5′App ligation end')
    g.react('adapter_ligation','Ligate preadenylated3′adapter to tRNA3′OH',StepKind.LIGATION,((trna,InputRole.TEMPLATE),(activated,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST),(ligation_cond,InputRole.CONDITION)),(adapted,),geometry=AdapterLigationGeometry.known('single-strand',ast,statement='Published5′P precursor is preadenylated by Mth; ddC prevents adapter concatemerization and remains the physical3′terminal base.'))
    gel=g.input('ligation_gel','10%denaturingPAGE;excise95–125nt',MaterialKind.SELECTION)
    clean=g.product('clean_trna','gel-purified adapter-ligated tRNA',MaterialKind.MOLECULAR,state=adapted.state)
    gw=g.product('ligation_gel_waste','excess adapters/out-of-window gel material',MaterialKind.WASTE)
    g.react('ligation_cleanup','Separate ligated tRNA from excess adapters',StepKind.SELECTION,((adapted,InputRole.TEMPLATE),(gel,InputRole.SELECTION)),(clean,gw),changes_molecule=False);g.discard(gw,'physically outside excised95–125nt band')
    primer=g.input('rt_oligo','primer-dependent5′pRN/iSp18 RT primer',MaterialKind.OLIGO,state=_single('physical RT primer',rt_parts(),mod5='P'),source='Published Methods404/TableS4')
    rt=g.input('tgirt','TGIRT reverse transcriptase (InGex)',MaterialKind.CATALYST)
    rt_cond=g.input('rt_condition','500 nM TGIRT, low-salt 75 mM KCl, 42 °C for 16 h, 125 nM primer/template',MaterialKind.CONDITION)
    cdna=g.product('full_length_cdna','extended single-strand cDNA target',MaterialKind.MOLECULAR,state=_single('physical cDNA target',list(CDNA),mod5='P',mod3='OH'))
    rna=g.product('rt_template_rna','RNA templates remain after RT',MaterialKind.MOLECULAR,state=clean.state)
    g.react('reverse_transcription','Primer-dependent prolonged low-salt TGIRT readthrough',StepKind.REVERSE_TRANSCRIPTION,((clean,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST),(rt_cond,InputRole.CONDITION)),(cdna,rna))
    naoh=g.input('rna_hydrolysis','1µL5MNaOH;95°C3min',MaterialKind.CONDITION)
    ctarget=g.product('clean_cdna','cDNA target after RNA hydrolysis',MaterialKind.MOLECULAR,state=cdna.state)
    hydro=g.product('degraded_rna','RNA hydrolysis products; not removed by hydrolysis',MaterialKind.MOLECULAR)
    g.react('hydrolyse_rna','Hydrolyse RNA templates',StepKind.CHEMICAL_CONVERSION,((cdna,InputRole.TEMPLATE),(rna,InputRole.TEMPLATE),(naoh,InputRole.CONDITION)),(ctarget,hydro))
    size=g.input('cdna_size_selection','10% denaturing PAGE, 60–150 nt',MaterialKind.SELECTION)
    excised=g.product('excised_cdna','Excised gel containing the selected cDNA',MaterialKind.MOLECULAR,state=ctarget.state)
    waste=g.product('size_waste','unextended primer/out-of-window gel material',MaterialKind.WASTE)
    g.react('select_cdna','Excise the 60–150 nt gel region',StepKind.SELECTION,
            ((ctarget,InputRole.TEMPLATE),(size,InputRole.SELECTION)),(excised,waste),
            changes_molecule=False)
    g.discard(waste,'Material excluded with the remainder of the gel')
    recovery = g.input('cdna_recovery_condition', 'Crushed-gel elution followed by ethanol precipitation',
                       MaterialKind.SELECTION)
    sized = g.product('sized_cdna', 'Recovered size-selected cDNA', MaterialKind.MOLECULAR,
                      state=ctarget.state)
    recovery_waste = g.product('cdna_recovery_waste', 'Residual gel and precipitation fractions',
                               MaterialKind.WASTE)
    g.react('recover_cdna', 'Recover cDNA from the excised gel', StepKind.CLEANUP,
            ((excised, InputRole.TEMPLATE), (recovery, InputRole.SELECTION)), (sized, recovery_waste),
            changes_molecule=False)
    g.discard(recovery_waste, 'Removed during elution and precipitation')
    g.declare_reviewed_scope((recovery.id, 'recover_cdna'), SOURCE)
    g.mark_terminal(Terminal(hydro.id,Disposition.UNRESOLVED,'Hydrolysis creates fragments/nucleotides. Their individual recovery through source PAGE/ethanol purification is unquantified, not an asserted discard.'))
    enzyme=g.input('circligase','CircLigase ssDNA ligase',MaterialKind.CATALYST)
    circ_cond=g.input('circularization_condition','1 mM ATP, 50 mM MgCl2, 1 M betaine; 60 °C for 3 h, then 80 °C for 10 min',MaterialKind.CONDITION)
    circle=g.product('circular_cdna','ss full-length tRNA cDNA circle',MaterialKind.MOLECULAR,state=CircleScene(),chemical_state=CLOSED)
    g.react('circularize','Close5′phosphorylated cDNA intramolecularly',StepKind.CIRCULARIZATION,((sized,InputRole.TEMPLATE),(enzyme,InputRole.CATALYST),(circ_cond,InputRole.CONDITION)),(circle,),geometry=CircularizationGeometry.known('single-strand intramolecular ligation',statement='Published CircLigase closes RT-primer5′P to cDNA3′OH; physical iSp18 remains in the circle.'))
    used=g.product('pcr_aliquot','one-fifth circle sample for PCR',MaterialKind.MOLECULAR,
                   state=circle.state, chemical_state=circle.chemical_state)
    rest=g.product('unused_circles','remaining four-fifths circle sample',MaterialKind.MOLECULAR,state=circle.state, chemical_state=circle.chemical_state)
    aliquot_rule=g.input('circle_aliquot_rule','one-fifth circularization sample',MaterialKind.CONDITION)
    sampling_source = 'Behrens et al. published PMC8062790, cDNA circularization and library construction PCR, line 410'
    g.react('sample_circles', 'Use one-fifth of the circularization reaction directly in PCR',
            StepKind.SAMPLING, ((circle, InputRole.TEMPLATE), (aliquot_rule, InputRole.CONDITION)),
            (used, rest), changes_molecule=False, source=sampling_source)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                             'Source uses one-fifth; remaining sample handling unassigned.'))
    forward_body=Construct([Segment('Source forward primer',MIM_FORWARD)],
                           name='Source forward primer with 3′ phosphorothioate')
    f=g.input('library_forward','source forward; terminal phosphorothioate',MaterialKind.OLIGO,
              state=forward_body,source='Published Methods410/TableS4')
    reverse_body=Construct([Segment('P7 primer prefix',MIM_REVERSE[:24]),
              Segment('six-base sample index','N'*6,placeholder=True,length_bp=6,feature=INDEX),
              Segment('reverse annealing end',MIM_REVERSE[30:],note='terminal phosphorothioate')],
              name='Source indexed reverse primer')
    r=g.input('library_reverse','six-base indexed reverse; terminal phosphorothioate',MaterialKind.OLIGO,
              state=reverse_body,source='Published Methods410/TableS4')
    pol=g.input('library_polymerase','KAPA HiFi DNA polymerase in GC buffer',MaterialKind.CATALYST)
    pcr_cond=g.input('library_pcr_program','95 °C 3 min; 5–6 cycles of 98 °C 20 s, 62 °C 30 s, 72 °C 30 s',MaterialKind.CONDITION)
    reagents = ((f, InputRole.STRUCTURAL), (r, InputRole.STRUCTURAL),
                (pol, InputRole.CATALYST))
    native = first_copy_reference(used.chemical_state)
    extension=PrimerExtension(native,forward_body,21,
        'The forward site in the RT-left handle supports copying across the circle closure. '
        'The projection spans the uninterrupted DNA tract before iSp18; physical termination '
        'and the fate of copies at the spacer are unassigned.')
    first_product=extension.product('Representative first PCR copy before the spacer boundary')
    copy_scene=_single(first_product.name,list(first_product))
    copied=g.product('first_library_copy',first_product.name,MaterialKind.MOLECULAR,
                     state=copy_scene,chemical_state=first_product)
    g.react('first_library_extension', 'INFERRED — Copy the uninterrupted DNA tract within the source PCR',
            StepKind.EXTENSION, ((used, InputRole.TEMPLATE), *reagents), (copied,),
            source=sampling_source)
    g.annotate(DetailView(
        'first_library_extension', 'INFERRED — first contact on the bounded circular template window',
        extension.statement, state=extension.rows()))
    reverse_footprint=len(MIM_REVERSE[30:])
    indexed_extension=PrimerExtension(first_product,reverse_body,reverse_footprint,
        'The source reverse primer has a 22-base site inside the RT-right copy. '
        'The six-base index and P7 arm form the primer’s 5′ extension. This first index-bearing '
        'copy uses the DNA tract already copied before the physical spacer.')
    indexed_copy=indexed_extension.product('Representative first indexed reverse copy')
    paired_scene=Scene()
    paired_scene.strand('first forward copy',list(first_product),label='first forward-primer copy')
    site_part=list(first_product)[-1].name
    site_shift=indexed_extension.site()[0]-first_product.span(site_part)[0]
    paired_scene.anneal('indexed reverse copy',list(indexed_copy),to='first forward copy',
                       pair=('reverse annealing end',site_part),shift=site_shift,
                       unpaired=('P7 primer prefix',*(part.name for part in indexed_copy if part.placeholder)),
                       label='paired local copy with indexed P7 overhang')
    paired=g.product('indexed_library_copy','Paired regional library precursor after reverse extension',
                     MaterialKind.MOLECULAR,state=paired_scene,chemical_state=indexed_copy)
    g.react('indexed_reverse_extension','Extend the indexed reverse primer on the first PCR copy',
            StepKind.EXTENSION,((copied, InputRole.TEMPLATE), *reagents),
            (paired,),geometry=indexed_extension)
    completion = PrimerExtension(
        paired.chemical_state, f.state, len(MIM_FORWARD),
        'The full forward primer contact is present on the modeled indexed reverse copy. '
        'The next bounded copy preserves the I1 adapter barcode and six-base sample index.')
    observed_identifiers = [
        (part.feature, part.top) for part in completion.product() if part.feature]
    displayed_identifiers = [(part.feature, part.top) for part in FINAL_LIBRARY if part.feature]
    if observed_identifiers != displayed_identifiers:
        raise ValueError('The representative mim library must retain the copied I1 and PCR indexes')
    def _fixed(construct):
        return ''.join('-' if part.placeholder or part.is_role_token() else part.top for part in construct)
    if _fixed(completion.product()).replace('-', '') != _fixed(FINAL_LIBRARY).replace('-', ''):
        raise ValueError('The displayed mim library must equal the computed completed copy')
    amp=g.product('amplified','primer-derived PCR product',MaterialKind.MOLECULAR,state=FINAL_LIBRARY)
    continuation = StrandPCRGeometry(
        paired_scene,
        (PCRStrandContact('indexed reverse copy', f.id, forward_body, completion.anneal_nt),),
        'The retained regional reverse copy contains the forward-primer footprint. '
        'The original circles remain separate template classes. Overall duplex occupancy '
        'and the selected index remain open.',
        template_id=paired.id,
    )
    g.react('library_pcr','Complete amplification within the published PCR program',
            StepKind.PCR,((paired, InputRole.TEMPLATE), (used, InputRole.TEMPLATE), *reagents, (pcr_cond, InputRole.CONDITION)),(amp,),
            geometry=continuation)
    finishing_source = 'Behrens et al. published STAR Methods, PMC8062790 JATS line 410'
    column = g.input('library_cleanup', 'DNA Clean & Concentrator-5 silica column',
                     MaterialKind.SELECTION, source=finishing_source)
    eluate = g.product('post_pcr_eluate', 'Column-recovered amplified library',
                       MaterialKind.MOLECULAR, state=amp.state)
    column_waste = g.product('post_pcr_column_waste', 'Excluded column fractions',
                             MaterialKind.WASTE)
    g.react('library_purify', 'Recover amplified library DNA from the cleanup column',
            StepKind.CLEANUP, ((amp, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
            (eluate, column_waste), changes_molecule=False, source=finishing_source)
    g.discard(column_waste, 'Outside the recovered library eluate.')
    gel = g.input('library_gel', 'Source 8% PAGE, 130–220 bp selected region',
                  MaterialKind.SELECTION, source=finishing_source)
    band = g.product('library_gel_band', 'Excised gel containing selected library DNA',
                     MaterialKind.MOLECULAR, state=eluate.state)
    off_band = g.product('library_gel_waste', 'Gel regions outside the selected interval',
                         MaterialKind.WASTE)
    g.react('select_library_band', 'Excise the 130–220 bp band',
            StepKind.SELECTION, ((eluate, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
            (band, off_band), changes_molecule=False, source=finishing_source)
    g.discard(off_band, 'Outside the excised interval.')
    water = g.input('library_gel_eluent', 'Water used for overnight gel elution',
                    MaterialKind.CONDITION, source=finishing_source)
    gel_eluate = g.product('library_gel_eluate', 'Recovered library DNA in water',
                           MaterialKind.MOLECULAR, state=band.state)
    g.react('elute_library_band', 'Recover DNA from the excised gel band',
            StepKind.EXTRACTION, ((band, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
            (gel_eluate,), changes_molecule=False, source=finishing_source)
    precipitation = g.input('library_precipitation_conditions',
                            'Ethanol precipitation and Tris resuspension',
                            MaterialKind.CONDITION, source=finishing_source)
    lib = g.product('library_library', 'Purified mim-tRNAseq library',
                    MaterialKind.LIBRARY, state=gel_eluate.state)
    w = g.product('library_cleanup_waste', 'Excluded precipitation fractions',
                  MaterialKind.WASTE)
    g.react('recover_library', 'Precipitate recovered DNA and resuspend the library',
            StepKind.CLEANUP,
            ((gel_eluate, InputRole.TEMPLATE), (precipitation, InputRole.CONDITION)),
            (lib, w), changes_molecule=False, source=finishing_source)
    g.discard(w, 'Outside the recovered library pellet.')
    g.declare_reviewed_scope((gel.id, 'select_library_band', water.id, 'elute_library_band',
                              precipitation.id, 'recover_library'), finishing_source)
    qc_source = 'Behrens et al. STAR Methods, cDNA circularization and library construction PCR, JATS line 410'
    qc_sample = g.product('library_qc_sample', 'Analytical aliquot of the purified library',
                          MaterialKind.MOLECULAR, state=lib.state)
    retained = g.product('library_retained', 'Purified library retained for sequencing',
                         MaterialKind.LIBRARY, state=lib.state)
    g.react('sample_library_qc', 'Reserve a separate library aliquot for quantification',
            StepKind.SPLIT, ((lib, InputRole.TEMPLATE),), (qc_sample, retained),
            changes_molecule=False, source=qc_source)
    assay = g.input('library_qubit', 'Qubit dsDNA HS assay', MaterialKind.CONDITION)
    measurement = g.product('library_qc', 'Measured dsDNA library concentration', MaterialKind.QC)
    g.react('measure_library_qc', 'Measure dsDNA concentration on the analytical aliquot',
            StepKind.GENERIC, ((qc_sample, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
            (measurement,), changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(measurement.id, Disposition.QC, 'Source quantification before NextSeq.'))
    g.declare_reviewed_scope(('sample_library_qc', retained.id, assay.id, 'measure_library_qc'), qc_source)
    instrument = g.input('nextseq', 'Illumina NextSeq', MaterialKind.CONDITION, source=qc_source)
    loaded = g.product('loaded_library', 'Purified source library submitted to NextSeq',
                       MaterialKind.LIBRARY, state=retained.state)
    g.react('load_library', 'Submit the reserved library to NextSeq',
            StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
            (loaded,), changes_molecule=False, source=qc_source)
    g.declare_reviewed_scope((instrument.id, 'load_library', loaded.id), qc_source)
    g.sequence(loaded, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS, acquired_roles=("Read 1",),
        unassigned_roles=("Index 1 (i7)", "Read 2"),
        read_uses={"Read 1": "extract_then_include"},
        limitation=SEQUENCING_INTRO + ' ' + SEQUENCING_UNAVAILABLE
        + ' Cutadapt assigns sample identity from the first 10 bases of the source '
          'ligation adapters, then trims the two leading RN bases. This processing '
          'does not establish which physical index reads were acquired.'))
    g.declare_reviewed_scope(('native_trna','adapter_precursor','mth','preadenylate','adapter_ligase','adapter_ligation_condition','adapter_ligation','ligation_gel','ligation_cleanup','rt_oligo','tgirt','rt_condition','reverse_transcription','rna_hydrolysis','hydrolyse_rna','cdna_size_selection','select_cdna','circligase','circularization_condition','circularize','circle_aliquot_rule','sample_circles','library_forward','library_reverse','library_polymerase','library_pcr_program','first_library_extension','indexed_reverse_extension','library_pcr','library_cleanup','library_purify','library_library'),SOURCE)
    return g.require_publishable()
