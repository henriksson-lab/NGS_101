"""Yu2012 TAB-seq: source-owned protection/oxidation and native WGBS boundary."""
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, complement_segments
from endprep import ligation_product_scene
from protocol_model import role
from base_conversion import BasePath
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import DepositedReadLayout, DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind
import seqprimers as sp

def tab_path(base):
 paths={'5hmC':('5hmC','5gmC','5gmC','5gmC','C'),
        '5mC':('5mC','5mC','5caC','U','T'),
        'C':('C','C','C','U','T')}
 if base not in paths:raise ValueError('TAB-seq input must be C,5mC or5hmC')
 return BasePath(paths[base])
GLUCOSYLATION_MIN=60
OXIDATION_2012_MIN=90
H1_DEPOSIT = 'GSE36173 GSM882246, H1 human ES cells (paired-end), Extraction protocol'
H1_LIBRARY_SOURCE = 'Yu et al., Cell 2012 Extended Experimental Procedures, Library Generation, p. S3'
H1_CPG_WINDOW = 'AAGCGAT'
H1_REFERENCE_SOURCE = 'UCSC hg18 chr6:31,244,091–31,244,097 within the published H1 Fig. 2A region'
TITLE='TAB-seq — TET-assisted bisulfite sequencing'
NOTES='01_tab_seq.html'
SOURCE='<a href="https://doi.org/10.1016/j.cell.2012.04.027">Yu et al., Cell2012</a>, ExperimentalProcedures144–146; authors\' later published2012 detailed protocol PMC3641661 is a separately scoped companion reference.'
SUMMARY='βGT protects5hmC as5gmC; mTet1 oxidizes5mC to5caC. After bisulfite conversion and DNA copying, original5hmC positions preferentially reportC while C/5mC positions reportT.'
CAVEAT='Physical5gmC-bearing originals are distinct from normalC daughter-DNA readout. Conversion is not assumed complete. The inferred H1 reference separates pre-bisulfite end preparation, methylated adapter ligation and gel recovery. Native adapter, index and primer geometry and the H1 matched-run cycle setting remain unassigned. The authors’ whole-genome protocol cites Illumina guide 15021861 Rev A, which remains inaccessible. A separate reference shows the geometry in Rev B. No canonical TruSeq shell or fixed index width is substituted. The source authors’ H1 whole-genome library example specifies MethylCode conversion and an analytical qPCR aliquot to set cycle count before PfuTurbo Cx Hotstart production PCR; the published Cell Extended Experimental Procedures support the library preparation scope.'
FINAL_LIBRARY=Construct([role('native WGBS endA; sequence/geometry unassigned'),role('daughter DNA:original5hmC can readC; originalC/5mC can readT'),role('native opposite/index end; identity/count/width unassigned')],name='TAB native WGBS readout reference')
FINAL_CAPTION='Native endpoint roles; original modification is not copied as a glucose group onto daughter DNA.'
SEQ_PRIMERS=()
SEQUENCING_INTRO='The study deposit GSM882246 identifies its H1 sample as paired-end on HiSeq 2000.'
ENA_RUNS = ('SRR449066', 'SRR449067')
ENA_RUN_XML = 'https://www.ebi.ac.uk/ena/browser/api/xml/'
H1_SRA_XML = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
              '?db=sra&id=SRX131673&rettype=full&retmode=xml')
SEQUENCING_UNAVAILABLE=(
 'The two HiSeq 2000 runs in SRX131673 each deposit fixed 50-base forward and reverse reads. '
 'ENA places the application read starts at bases 1 and 51. NCBI SRA independently reports '
 '50 bases for both reads with zero length standard deviation. The published Extended '
 'Experimental Procedures describe 2 × 101 sequencing for the study. Its relation to the '
 'stored H1 reads, index acquisition and native primer contacts remain open.'
)
SEQUENCING_ENDING=SEQUENCING_UNAVAILABLE
SHOW_READ_CONTENT=False
READ_SPECS = (
    sp.read_spec('Read 1', '50 deposited', 'Genomic bisulfite sequence for cytosine calls', 'include'),
    sp.read_spec('Read 2', '50 deposited', 'Bisulfite sequence from the opposite end of the paired library fragment', 'include'),
)


def sites(stage, context=False, include_controls=True, *, ends=None):
    """Draw conditional physical CpG states on an H1 reference window."""
    reaction = ("initial", "protected", "oxidized", "converted", "copied").index(stage)
    scene = Scene()
    populations = ["genomic DNA"]
    if include_controls:
        populations.append("independent spike-in control DNA")
    for population in populations:
        for origin in ("C", "5mC", "5hmC"):
            state = tab_path(origin).after(reaction)
            symbol = state if state in ("C", "U", "T") else "C"
            genomic = population == 'genomic DNA'
            context_seq = (H1_CPG_WINDOW[:3] + symbol + H1_CPG_WINDOW[4:]
                           if genomic else symbol + "G")
            base = Segment(f"CpG site originally {origin}", context_seq, inferred=genomic,
                           note=f"Selected CpG base state: {state}")
            paired = stage in ("initial", "protected", "oxidized", "copied")
            if paired:
                parts = [Segment("upstream flank", "X" * 8, placeholder=True),
                         base, Segment("downstream flank", "X" * 8, placeholder=True)]
            else:
                parts = [role("upstream flank"), base, role("downstream flank")]
            paired_insert = parts
            if context:
                parts = [role("unassigned WGBS end A"), *parts, role("unassigned WGBS end B")]
            name = f"{population}, original {origin}"
            end_class = {"blunt": "; blunt reference", "tailed": "; 3′ dA-tailed reference"}.get(ends, "")
            tail = [Segment("3′ dA", "A", inferred=True)] if ends == "tailed" else []
            scene.strand(name, [*parts, *tail], label=f"{name} → {state}{end_class}")
            if paired:
                opposite = complement_segments(paired_insert)
                opposite_base = opposite[1]
                partner = name + ", opposite strand"
                scene.anneal(partner, [*opposite, *tail], to=name,
                             pair=(opposite_base.name, base.name),
                             label="Representative paired PCR daughter window" if stage == "copied"
                             else "Representative paired genomic window")
                if context:
                    scene.note(name, "The genomic core remains paired after adapter ligation. "
                               "The outer adapter junctions and opposite arms remain unassigned.")
                if tail:
                    for strand in (name, partner):
                        scene.overhang(strand, "3′ dA", polarity="3-prime", owner="substrate")
    return scene

def wgbs_rev_b_contact(*, sealed=False):
    """Regional guide view with no study adapter or methylation-site assignment."""
    insert = Segment("genomic duplex window", "X" * 12, placeholder=True)
    genomic_opp = complement_segments([insert])[0]
    da = Segment("Rev B genomic 3′ dA", "A", inferred=True)
    opposite_da = Segment("Rev B opposite genomic 3′ dA", "A", inferred=True)
    dt = Segment("Rev B methylated adapter 3′ dT", "T", inferred=True)
    adapter = Segment("methylated adapter duplex window", "X" * 8, placeholder=True)
    if sealed:
        left = Segment("left methylated adapter duplex window", adapter.top, placeholder=True)
        construct = Construct((left, dt, insert, da, adapter))
        return ligation_product_scene(construct, insert.name, da.name,
                                      label="Rev B reference sealed junctions")
    adapter_opp = complement_segments([adapter])[0]
    scene = Scene()
    scene.strand("genomic strand", (insert, da), mod5="P",
                 label="INFERRED — Rev B genomic end geometry")
    scene.anneal("opposite genomic strand", (genomic_opp, opposite_da), to="genomic strand",
                 pair=(genomic_opp.name, insert.name), mod5="P")
    scene.anneal("methylated adapter strand", (adapter, dt), to="genomic strand",
                 pair=(dt.name, da.name), label="INFERRED — Rev B methylated adapter end")
    scene.anneal("opposite adapter strand", (adapter_opp,), to="methylated adapter strand",
                 pair=(adapter_opp.name, adapter.name))
    scene.overhang("methylated adapter strand", dt.name, polarity="3-prime", owner="adapter",
                   text="Rev B adapter dT paired to fragment dA")
    return scene



def wgbs_rev_b_primer_contacts():
    """Two symbolic first-cycle contacts in separately denatured reference strands."""
    contact = Segment("Adapter-end priming window", "XXXXXXXX", placeholder=True)
    paired_primer, = complement_segments((contact,))
    scene = Scene()
    for side in ("first", "opposite"):
        template_name = f"{side} reference strand"
        scene.strand(template_name,
                     (role("Other adapter end"), role("Bisulfite-treated insert"), contact),
                     label=f"{side.capitalize()} reference strand, written 5′ to 3′")
        scene.anneal(f"{side} primer function", (paired_primer,), to=template_name,
                     pair=(paired_primer.name, contact.name),
                     label=f"{side.capitalize()} primer function from the same cocktail")
        scene.note(template_name, "The contact window and primer lengths are symbolic.")
    return scene

def clean(g,key,template,label):
 reagent=g.input(key+'_reagent',label,MaterialKind.SELECTION)
 kept=g.product(key+'_retained','recovered '+template.label,MaterialKind.MOLECULAR,state=template.state)
 waste=g.product(key+'_waste','source physical removed fraction; composition unassigned',MaterialKind.WASTE)
 g.react(key,label,StepKind.CLEANUP,((template,InputRole.TEMPLATE),(reagent,InputRole.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Source physical column/wash fractions; modification-specific recovery not assumed complete.')
 return kept

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 dna=g.input('dna','Human H1 genomic DNA',MaterialKind.BIOLOGICAL,state=sites('initial',include_controls=False),primary=True)
 shear=g.input('shear','Source sonication; native fragment-size distribution unassigned',MaterialKind.CONDITION)
 fragmented=g.product('fragmented','Sonicated genomic DNA and calibration material',MaterialKind.MOLECULAR,state=sites('initial'))
 controls=g.input('controls','Source C/5mC/5hmC calibration DNA',MaterialKind.MOLECULAR)
 combined=g.product('genomic_and_controls','H1 genomic DNA with the documented control contribution',
                    MaterialKind.MOLECULAR,state=sites('initial'),source=H1_LIBRARY_SOURCE)
 g.react('add_control','Add the calibration material before fragmenting the H1 sample',StepKind.POOL,
         ((dna,InputRole.TEMPLATE),(controls,InputRole.TEMPLATE)),(combined,),changes_molecule=False,
         source=H1_LIBRARY_SOURCE)
 g.react('sonicate','Sonicate genomic DNA before treatment',StepKind.FRAGMENTATION,
         ((combined,InputRole.TEMPLATE),(shear,InputRole.CONDITION)),(fragmented,))
 g.declare_reviewed_scope(('add_control',), 'Yu et al., Extended Experimental Procedures, H1 controls, p. S2')
 g.declare_reviewed_scope(('dna', 'shear', 'sonicate'),
                         'Yu et al. (2012), Results, Generation of Base-Resolution Maps of 5hmC in Embryonic Stem Cells, and '
                         'Experimental Procedures, Glucosylation and Oxidation of Genomic DNA. '
                         'Selected human H1 genomic DNA is sonicated before the modification reactions.')
 bgt=g.input('beta_gt',f'wild-type βGT;2012 source1µM,37°C{GLUCOSYLATION_MIN}min',MaterialKind.CATALYST)
 udp=g.input('udp_glucose','UDP-glucose, source glucose donor',MaterialKind.MOLECULAR)
 glucosylation_buffer=g.input('glucosylation_buffer','Source HEPES/MgCl2 reaction buffer',MaterialKind.CONDITION)
 protected=g.product('protected','glucosylated genomic/control DNA',MaterialKind.MOLECULAR,state=sites('protected'))
 g.react('glucosylate','Protect original 5hmC as 5gmC',StepKind.CHEMICAL_CONVERSION,
         ((fragmented,InputRole.TEMPLATE),(bgt,InputRole.CATALYST),
          (udp,InputRole.STRUCTURAL),(glucosylation_buffer,InputRole.CONDITION)),(protected,))
 protected=clean(g,'glucose_cleanup',protected,'2012 QIAquick Nucleotide Removal Kit')
 tet=g.input('mtet1',f'recombinant mTet1;2012 source3µM,37°C{OXIDATION_2012_MIN}min',MaterialKind.CATALYST)
 oxidation_source = "Yu et al. (2012), Experimental Procedures, Glucosylation and Oxidation of Genomic DNA"
 iron = g.input('tet_iron', 'Ammonium iron(II) sulfate, Fe(II) cofactor', MaterialKind.MOLECULAR,
                source=oxidation_source)
 ketoglutarate = g.input('tet_ketoglutarate', 'α-Ketoglutarate co-substrate',
                         MaterialKind.MOLECULAR, source=oxidation_source)
 cofactors = g.input('tet_cofactors', 'HEPES, ascorbate, DTT, NaCl and ATP',
                     MaterialKind.CONDITION, source=oxidation_source)
 oxidized=g.product('oxidized','protected DNA after5mC oxidation to5caC',MaterialKind.MOLECULAR,state=sites('oxidized'))
 g.react('oxidize','Oxidize 5mC while protected 5gmC remains',StepKind.CHEMICAL_CONVERSION,
         ((protected,InputRole.TEMPLATE),(tet,InputRole.CATALYST),
          (iron,InputRole.STRUCTURAL),(ketoglutarate,InputRole.STRUCTURAL),
          (cofactors,InputRole.CONDITION)),(oxidized,),source=oxidation_source)
 g.declare_reviewed_scope(('tet_iron', 'tet_ketoglutarate'), oxidation_source)
 protease=g.input('proteinase','source proteinaseK treatment; exact2012 conditions unassigned',MaterialKind.CATALYST)
 deprot=g.product('deproteinized','deproteinized oxidized DNA',MaterialKind.MOLECULAR,state=oxidized.state)
 g.react('proteolyse','ProteinaseK treatment after oxidation',StepKind.DEPROTEINIZATION,((oxidized,InputRole.TEMPLATE),(protease,InputRole.CATALYST)),(deprot,))
 purified=clean(g,'biospin',deprot,'MicroBioSpin30 columns')
 purified=clean(g,'qiagen',purified,'2012 QIAquick PCRPurification;2012 companion specifies NucleotideRemoval instead')
 repair=g.input('wgbs_repair_mix','End repair supply for the H1 library reference',MaterialKind.CATALYST,
                inferred=True,source=H1_LIBRARY_SOURCE)
 repaired=g.product('wgbs_repaired','End-repaired genomic and spike-in DNA',
                    MaterialKind.MOLECULAR,state=sites("oxidized", ends="blunt"),
                    inferred=True,source=H1_LIBRARY_SOURCE)
 g.react('wgbs_repair','INFERRED — end-repair treated human DNA before bisulfite',
         StepKind.END_REPAIR,((purified,InputRole.TEMPLATE),(repair,InputRole.CATALYST)),
         (repaired,),source=H1_LIBRARY_SOURCE)
 tail=g.input('wgbs_tail_mix','Adenylation supply for the H1 library reference',MaterialKind.CATALYST,
              inferred=True,source=H1_LIBRARY_SOURCE)
 tailed=g.product('wgbs_tailed','Adenylated pre-conversion fragments',
                  MaterialKind.MOLECULAR,state=sites("oxidized", ends="tailed"),
                  inferred=True,source=H1_LIBRARY_SOURCE)
 g.react('wgbs_tail','INFERRED — adenylate the ends of the repaired DNA',
         StepKind.TAILING,((repaired,InputRole.TEMPLATE),(tail,InputRole.CATALYST)),
         (tailed,),source=H1_LIBRARY_SOURCE)
 methylated_adapter=Scene()
 methylated_adapter.strand(
     'adapter stock',
     [Segment('unassigned adapter structure', '[5mC-containing TruSeq genomic adapter stock]',
              placeholder=True)],
     label='H1 library example adapter stock',
 )
 adapter=g.input('wgbs_adapter','Methylated TruSeq genomic adapter class; strand orders unresolved',
                 MaterialKind.ADAPTER,state=methylated_adapter,inferred=True,source=H1_LIBRARY_SOURCE)
 ligase=g.input('wgbs_ligase','Ligation supply for the H1 library reference',
                MaterialKind.CATALYST,inferred=True,source=H1_LIBRARY_SOURCE)
 ligated=g.product('wgbs_ligated','Adapter-bearing pre-conversion fragment classes',
                   MaterialKind.MOLECULAR,state=sites('oxidized',True),inferred=True)
 g.react('wgbs_ligate','INFERRED — attach methylated sequencing adapters',
         StepKind.LIGATION,((tailed,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                            (ligase,InputRole.CATALYST)),(ligated,),
         geometry=AdapterLigationGeometry.unavailable(
             'The H1 library example names the methylated adapter class. Exact adapter '
             'strands, mating ends and protected methylcytosine positions remain open.',
             tailed.state, adapter.state),
         source=H1_LIBRARY_SOURCE)
 g.annotate(DetailView(
     'wgbs_ligate', 'INFERRED — Illumina WGBS Rev B reference contact',
     'Rev B describes the paired 3′ dA and 3′ dT for a methylated adapter. '
     'The companion study protocol cites Rev A, and the original H1 stock is unassigned.',
     wgbs_rev_b_contact()))
 g.annotate(DetailView(
     'wgbs_ligate', 'INFERRED — Illumina WGBS Rev B reference sealed junctions',
     'The ligation product retains both paired dA/dT contacts. The adapter bodies and the '
     'placement of methylated bases remain symbolic in this reference.',
     wgbs_rev_b_contact(sealed=True)))
 prepared=clean(g,'wgbs_gel',ligated,
                'H1 reference — recover ligated fragments with 200–600 bp inserts by 2% agarose gel before bisulfite')
 g.declare_reviewed_scope(('wgbs_repair_mix','wgbs_repair','wgbs_tail_mix','wgbs_tail',
                           'wgbs_adapter','wgbs_ligase','wgbs_ligate','wgbs_gel_reagent','wgbs_gel'),
                          H1_LIBRARY_SOURCE)
 bisulfite=g.input('bisulfite','Invitrogen MethylCode kit in the H1 library reference',
                   MaterialKind.CONDITION,inferred=True,source=H1_LIBRARY_SOURCE)
 converted=g.product('converted','physicalU/U/5gmC converted template strands',MaterialKind.MOLECULAR,state=sites('converted',True))
 g.react('bisulfite_convert','INFERRED — Bisulfite-convert treated DNA in the H1 reference',
         StepKind.CHEMICAL_CONVERSION,((prepared,InputRole.TEMPLATE),(bisulfite,InputRole.CONDITION)),
         (converted,),source=H1_LIBRARY_SOURCE)
 analytical = g.product('qpcr_aliquot', 'Analytical aliquot for KAPA Illumina library qPCR',
                        MaterialKind.MOLECULAR, state=converted.state, inferred=True)
 retained = g.product('pcr_template', 'Converted adapter-bearing DNA retained for production PCR',
                      MaterialKind.MOLECULAR, state=converted.state, inferred=True)
 g.react('allocate_qpcr', 'INFERRED — Allocate an analytical aliquot to select PCR cycle count',
         StepKind.SPLIT, ((converted, InputRole.TEMPLATE),), (retained, analytical),
         changes_molecule=False, source=H1_LIBRARY_SOURCE)
 qkit = g.input('library_qpcr_stock', 'KAPA Illumina library qPCR kit',
                MaterialKind.CONDITION, inferred=True, source=H1_LIBRARY_SOURCE)
 result = g.product('library_qpcr_result', 'Library qPCR measurement', MaterialKind.QC,
                    inferred=True)
 cycles = g.product('library_cycles', 'Sample-specific cycle count selected by library qPCR',
                    MaterialKind.CONDITION, inferred=True)
 g.react('measure_library_qpcr', 'INFERRED — choose the production cycle count from the library qPCR',
         StepKind.GENERIC, ((analytical, InputRole.ANALYTE), (qkit, InputRole.CONDITION)),
         (result, cycles), changes_molecule=False, source=H1_LIBRARY_SOURCE)
 g.mark_terminal(Terminal(result.id, Disposition.QC,
                         'Separate cycle-selection measurement. The KAPA Illumina family guide '
                         'requires both P5 and P7 contacts. The exact pre-amplification contacts '
                         'on converted H1 DNA and the assigned cycles remain open.'))
 g.declare_reviewed_scope(('allocate_qpcr', 'library_qpcr_stock', 'measure_library_qpcr'),
                          H1_LIBRARY_SOURCE)
 f=g.input('forward','native whole-genome library primerA; strand unassigned',MaterialKind.OLIGO)
 r=g.input('reverse','native whole-genome library primerB; index member/width unassigned',MaterialKind.OLIGO)
 pol=g.input('polymerase','PfuTurbo Cx Hotstart DNA polymerase in the H1 whole-genome library reference',
             MaterialKind.CATALYST, inferred=True, source=H1_LIBRARY_SOURCE)
 library=g.product('library','Amplified H1 library before gel purification',MaterialKind.LIBRARY,state=sites('copied',True))
 originals=g.product('originals','Modified original DNA and spike-in templates from the production aliquot',
                     MaterialKind.MOLECULAR,state=retained.state)
 g.react('library_pcr','INFERRED — Amplify converted adapter-bearing templates in the H1 reference',
         StepKind.PCR,((retained,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),
                       (pol,InputRole.CATALYST),(cycles,InputRole.CONDITION)),(library,originals),
         geometry=PCRGeometry.unavailable(
             retained.state, reason='The source-author H1 library example names PfuTurbo Cx Hotstart '
             'but leaves the two PCR footprints open. Rev B describes two primer functions at adapter '
             'ends in a single cocktail; the cited Rev A and original study primer orders remain open.'),
         source=H1_LIBRARY_SOURCE)
 g.annotate(DetailView(
     'library_pcr', 'INFERRED — Illumina WGBS Rev B reference primer contacts',
     'Rev B places the two primer functions of the TruSeq v2 PCR Primer Cocktail at the adapter '
     'ends. These are symbolic local contacts after template denaturation. The cited Rev A '
     'and the two H1 assay primer bodies and footprints remain open.',
     wgbs_rev_b_primer_contacts(),
 ))
 g.mark_terminal(Terminal(originals.id,Disposition.UNRESOLVED,'PCR readout doesnot establish destruction/removal of modified original strands or spike controls.'))
 gel = g.input('post_pcr_gel_stock', '2% agarose gel purification',
                MaterialKind.SELECTION, source=H1_DEPOSIT)
 purified = g.product('purified_library', 'Gel-purified H1 library',
                      MaterialKind.LIBRARY, state=library.state)
 gel_waste = g.product('post_pcr_gel_waste', 'Fractions outside the recovered gel product',
                       MaterialKind.WASTE)
 selected_gel = g.product('selected_pcr_gel_fraction', 'Gel fraction selected for H1 library recovery',
                          MaterialKind.MOLECULAR, state=library.state)
 g.react('select_pcr_gel_fraction', 'Separate amplified DNA on 2% agarose', StepKind.SELECTION,
         ((library, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
         (selected_gel, gel_waste), source=H1_DEPOSIT)
 extraction_waste = g.product('post_pcr_recovery_waste', 'Gel matrix and excluded recovery fractions',
                              MaterialKind.WASTE)
 g.react('purify_pcr_library', 'Recover amplified library from the selected gel fraction', StepKind.CLEANUP,
         ((selected_gel, InputRole.TEMPLATE),), (purified, extraction_waste), source=H1_DEPOSIT)
 g.discard(extraction_waste, 'The recovered library DNA supplies qPCR and the sequencer.')
 g.discard(gel_waste, 'The recovered library proceeds to quantification and sequencing.')
 final_qc = g.product('final_qpcr_aliquot', 'Analytical material for final KAPA library qPCR',
                      MaterialKind.QC, state=purified.state)
 final = g.product('sequencing_library', 'Quantified H1 library retained for paired-end sequencing',
                   MaterialKind.LIBRARY, state=purified.state)
 g.react('allocate_final_qpcr', 'Allocate an aliquot for final library quantification',
         StepKind.SPLIT, ((purified, InputRole.TEMPLATE),), (final, final_qc),
         changes_molecule=False, source=H1_DEPOSIT)
 qpcr_kit = g.input('final_qpcr_kit', 'KAPA library quantification assay for the purified H1 library',
                    MaterialKind.CONDITION, source=H1_DEPOSIT)
 assay_result = g.product('final_qpcr_result', 'Analytical library concentration measurement',
                           MaterialKind.QC)
 g.react('measure_final_qpcr', 'Measure the concentration of the analytical library aliquot',
         StepKind.GENERIC, ((final_qc, InputRole.TEMPLATE), (qpcr_kit, InputRole.CONDITION)),
         (assay_result,), changes_molecule=False, source=H1_DEPOSIT)
 g.mark_terminal(Terminal(assay_result.id, Disposition.QC, 'The qPCR assay remains separate from the library.'))
 g.declare_reviewed_scope(('post_pcr_gel_stock', 'select_pcr_gel_fraction', 'purify_pcr_library', 'allocate_final_qpcr',
                           'final_qpcr_kit', 'measure_final_qpcr', 'sequencing_library'), H1_DEPOSIT)
 instrument = g.input('h1_hiseq', 'Illumina HiSeq 2000', MaterialKind.CONDITION,
                      source=H1_DEPOSIT)
 submitted = g.product('h1_submission', 'Paired-end H1 TAB-seq library submitted to HiSeq',
                       MaterialKind.LIBRARY, state=final.state)
 g.react('submit_h1_library', 'Submit the retained H1 library to the HiSeq',
         StepKind.GENERIC, ((final, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
         (submitted,), changes_molecule=False, source=H1_DEPOSIT)
 g.declare_reviewed_scope((instrument.id, 'submit_h1_library', submitted.id), H1_DEPOSIT)
 g.sequence(submitted, SequencingPlan(
     library=FINAL_LIBRARY, acquired_roles=('Read 1', 'Read 2'),
     deposited_reads=tuple(DepositedReadLayout(run, (('Read 1', 50), ('Read 2', 50)), H1_SRA_XML)
                           for run in ENA_RUNS),
     limitation=SEQUENCING_UNAVAILABLE,
 ))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 g.add_source_item(SourceItem(
     'original_supplements_and_wgbs_oligos', 'Original spike-in and WGBS library orders',
     'The original Extended Experimental Procedures establish the H1 library preparation '
     'and control timing. The later TAB-seq protocol and the Rev. B guide provide scoped '
     'comparisons. Exact study adapter and primer orders and occupied contacts remain open.'))
 return g

REVIEWED=('controls','beta_gt','udp_glucose','glucosylation_buffer','glucosylate','glucose_cleanup_reagent','glucose_cleanup','mtet1','tet_cofactors','oxidize','proteinase','proteolyse','biospin_reagent','biospin','qiagen_reagent','qiagen','bisulfite','bisulfite_convert','forward','reverse','polymerase','library_pcr','library')
SPEC=SimpleNamespace(**{k:v for k,v in globals().copy().items() if k.isupper()},protocol_graph=protocol_graph,oligos=lambda:())
