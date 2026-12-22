"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from illumina import P7, P7_RC, TRUSEQ_P5_FULL, TRUSEQ_READ2
from pcr import PCRGeometry
import seqprimers as sp
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            DepositedReadLayout, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem, SequencingPlan, Terminal, Disposition)

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)),(out,),**kw);return out

def cleanup(g,key,x,label,condition=None):
    stock=g.input(key+'_condition',condition or label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=x.state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out

def qc(g, key, library):
    source = 'Published DIP-CAB-seq Supplementary Methods, Library Construction, pp. S6–S7.'
    retained = g.product(key + '_library', 'Library retained for sequencing pool',
                         K.LIBRARY, state=library.state)
    aliquot = g.product(key + '_qc_assay', 'Independent aliquot for library QC', K.QC)
    g.react(key + '_qc', 'Withdraw an analytical aliquot from the library', S.SPLIT,
            ((library, R.TEMPLATE),), (retained, aliquot), source=source)
    chip = g.input(key + '_qc_chip', 'Agilent 2100 Bioanalyzer DNA 1000 chip',
                   K.CONDITION, source=source)
    result = g.product(key + '_qc_result', 'Analytical size and concentration assessment', K.QC)
    g.react(key + '_qc_measure', 'Assess and quantify the analytical library aliquot',
            S.GENERIC, ((aliquot, R.TEMPLATE), (chip, R.CONDITION)), (result,),
            changes_molecule=False, source=source)
    g.mark_terminal(Terminal(result.id, Disposition.QC, 'Assay material remains separate from the pool.'))
    g.declare_reviewed_scope((key + '_qc', chip.id, key + '_qc_measure'), source)
    return retained

SOURCE='Published2015chemistrySI originaltitle/authors verified:source_pdf_49222db245fceaa530e3.pdf.txt Methods20–32,62–114,164–181/FigS1A223–227; mainpublisherpreview only. Not2021same-acronym5hmC assay.'
@dataclass(frozen=True)
class SelectedCytosine:
    target:str
    protected:bool=False
    inferred:bool=True
    def __post_init__(self):
        if self.target not in {'5fC','5caC'}:raise ValueError('Selected2015sourcefCorcaCclassrequired')
    def install_protection(self):
        if self.protected:raise ValueError('Protectionalreadyinstalled')
        return replace(self,protected=True)
    @property
    def installed_group(self):return ('O-ethylhydroxylamine-derived protection' if self.target=='5fC' else 'EDC/NHS-activated aminomethylbenzylazide conjugate') if self.protected else None
    def selected_bs_base(self):return 'C' if self.protected else 'U'
    def selected_reference_call(self):return 'C' if self.selected_bs_base()=='C' else 'T'
    def selected_first_copy(self):return 'G' if self.selected_bs_base()=='C' else 'A'

EPIGNOME = ("Illumina Whole-Genome Bisulfite Sequencing application note, Figure 1 (2014), "
            "https://jp.illumina.com/content/dam/illumina-marketing/documents/products/appnotes/"
            "appnote-methylseq-wgbs.pdf")
KIT_GUIDE = "Illumina TruSeq DNA Methylation Library Preparation Guide 15066014 Rev A, Figure 4 (2014)"
REFERENCE_5FC_RUNS = ("SRR1212044", "SRR1212045")


def copied_insert(selected):
    return [
        Segment("Unknown flanking sequence", "N" * 10, placeholder=True),
        Segment("Copy opposite selected base", selected.selected_first_copy(), inferred=True),
        Segment("Remaining unknown sequence", "N" * 10, placeholder=True),
    ]


def treated_strand(selected):
    base_label = "Protected 5fC or 5caC derivative" if selected.protected else "Uracil after bisulfite"
    state = Scene()
    state.strand("treated DNA", (
        Segment("Unknown flanking sequence", "N" * 10, placeholder=True),
        Segment(base_label, selected.selected_bs_base(), inferred=True),
        Segment("Remaining unknown sequence", "N" * 10, placeholder=True),
        Segment("Representative random-hexamer contact", "N" * 6, placeholder=True),
    ))
    return state


# Figure 4 of the kit guide ends both library adapters at ...CTCTTCCGATCT directly beside the
# insert, and the printed Index PCR Primer ends with the same bases. Each tag must therefore end
# in a stretch of its PCR primer's 3' sequence; only this shared 12-base suffix is drawn.
TAG_CONTACT = TRUSEQ_READ2[-12:]
assert TAG_CONTACT == TRUSEQ_P5_FULL[-12:]


def synthesis_tag():
    return (Segment("Synthesis-primer tag, 5′ extent unassigned", "[synthesis tag]",
                    placeholder=True, inferred=True),
            Segment("Read 2-side tag 3′ contact", TAG_CONTACT, inferred=True,
                    note="Shared 3′ end of the Read 2 adapter and the printed Index PCR Primer."))


def primer_initiated_copy(selected, template):
    parts = [
        *synthesis_tag(),
        Segment("random hexamer", "N" * 6, placeholder=True),
        *copied_insert(selected),
    ]
    sc = Scene()
    sc.strand("copy", parts, label="INFERRED — EpiGnome copied strand", mod3="OH")
    reference = template.state.strands["treated DNA"]
    sc.anneal("template", reference.segs, to="copy",
              pair=("Representative random-hexamer contact", "random hexamer"),
              label="Original bisulfite-treated DNA")
    return sc


def prepare_epignome(g, key, template, selected):
    primer_view = Scene()
    primer_view.strand("primer", (*synthesis_tag(), Segment("random hexamer", "N" * 6, placeholder=True)),
                       label="INFERRED — DNA Synthesis Primer")
    primer = g.input(key + "_random_primer", "DNA Synthesis Primer: tagged random hexamer",
                     K.OLIGO, state=primer_view, inferred=True, source=KIT_GUIDE)
    polymerase = g.input(key + "_copy_polymerase", "Uracil-tolerant DNA synthesis enzyme", K.CATALYST)
    copied = g.product(key + "_copied", "Representative 5′-tagged DNA copy of treated input",
                       K.MOLECULAR, state=primer_initiated_copy(selected, template),
                       inferred=True, source=EPIGNOME)
    g.react(key + "_random_copy", "INFERRED — copy single-stranded treated DNA from tagged hexamers",
            S.EXTENSION, ((template, R.TEMPLATE), (primer, R.STRUCTURAL),
                          (polymerase, R.CATALYST)), (copied,))
    tto_view = Scene()
    tto_view.strand("TTO", (Segment("Terminal-tagging tag, 5′ extent unassigned", "[TTO tag]",
                                    placeholder=True, inferred=True),
                            Segment("Read 1-side tag 3′ contact", TAG_CONTACT, inferred=True),
                            Segment("TTO random hexamer", "N" * 6, placeholder=True)),
                    mod3="block", label="INFERRED — terminal-tagging oligo")
    tto = g.input(key + "_tto", "EpiGnome terminal-tagging oligo with blocked 3′ end",
                  K.OLIGO, state=tto_view, inferred=True, source=EPIGNOME)
    retained = copied.state.strands["copy"]
    terminal = (Segment("Copied Read 1-side contact", revcomp(TAG_CONTACT), inferred=True),
                Segment("Copied terminal tag, extent unassigned", "[terminal tag copy]",
                        placeholder=True, inferred=True))
    tagged_view = Scene()
    tagged_view.strand("copy", (*retained.segs, *terminal), label="INFERRED — same DNA copy with two tags")
    tagged_view.junction("copy", retained.segs[-1].name, terminal[0].name, "Source-scoped 3′ tag boundary")
    tagged_view.note("copy", "The TTO hexamer pairs with the new strand's 3′ end, which is then "
                            "extended across the TTO tag. The original template and other material "
                            "remain in the reaction mixture.")
    tagged = g.product(key + "_tagged", "Representative DNA copy carrying a tag at each end",
                       K.MOLECULAR, state=tagged_view, inferred=True, source=EPIGNOME)
    g.react(key + "_terminal_tag", "INFERRED — tag the 3′ end of the new DNA strand",
            S.MAGIC, ((copied, R.TEMPLATE), (tto, R.STRUCTURAL)), (tagged,),
            reason="The vendor figure establishes terminal tagging and strand polarity. "
                   "The full tag lengths are not printed.")

    forward_view = Scene()
    forward_view.strand("primer", (Segment("P5 and Read 1 interval of Figure 4", TRUSEQ_P5_FULL,
                                           inferred=True),), label="INFERRED — Forward PCR Primer")
    forward = g.input(key + "_p5_primer", "TruSeq DNA Methylation Forward PCR Primer (P5 side)", K.OLIGO,
                      state=forward_view, inferred=True, source=KIT_GUIDE)
    reverse_view = Scene()
    reverse_view.strand("primer", (
        Segment("P7 flow-cell interval", P7, inferred=True),
        Segment("Index window", "N" * 6, placeholder=True, inferred=True,
                note="Reverse complement of the index read. Study index choice is unassigned."),
        Segment("Read 2 adapter interval", TRUSEQ_READ2, inferred=True),
    ), label="TruSeq DNA Methylation Kit Index PCR Primer family")
    reverse = g.input(key + "_p7_primer", "TruSeq DNA Methylation Index PCR Primer (P7 side)", K.OLIGO,
                      state=reverse_view, inferred=True, source=KIT_GUIDE + ", p. 17")
    pcr_mix = g.input(key + "_pcr_mix", "EpiGnome PCR enzyme mix", K.CATALYST)
    sequenced_insert = complement_segments(copied_insert(selected))
    amplicon = Scene.duplex([
        Segment("P5 and Read 1 arm", TRUSEQ_P5_FULL, inferred=True),
        *sequenced_insert,
        Segment("Random-hexamer copy", "N" * 6, placeholder=True),
        Segment("Read 2 arm complement", revcomp(TRUSEQ_READ2), inferred=True),
        Segment("Index window", "N" * 6, placeholder=True, inferred=True,
                note="Width from the kit Index PCR Primers. Study index choice is unassigned."),
        Segment("P7 complement flow-cell interval", P7_RC, inferred=True),
    ], label="INFERRED — vendor-family duplex in Read 1 orientation")
    amplicon.note("bottom", "Read 1 copies the first-synthesis strand. Figure 4 places its "
                             "5′ synthesis-derived tag at the P7 end and its 3′ terminal tag at the P5 end.")
    amplified = g.product(key + "_amplified", "Illumina-compatible amplified library preparation",
                          K.MOLECULAR, state=amplicon, inferred=True, source=KIT_GUIDE)
    g.react(key + "_pcr", "INFERRED — amplify the di-tagged DNA and install flow-cell ends",
            S.PCR, ((tagged, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                    (pcr_mix, R.CATALYST)), (amplified,),
            geometry=PCRGeometry.unavailable(
                tagged.state, reason="The guide prints the Index PCR Primer and the final library. "
                                     "The full tag lengths, and so the primer footprints, are not printed."))
    g.declare_reviewed_scope(
        (primer.id, polymerase.id, key + '_random_copy', tto.id, key + '_terminal_tag',
         forward.id, reverse.id, pcr_mix.id, key + '_pcr'), EPIGNOME + '; ' + KIT_GUIDE)
    return amplified


def make_lib(g,key,x,selected=None):
    if key == "input":
        x = op(g, "input_kit", x, "Prepare the separate nonenriched input library",
               reagent="Source independent matched non-enriched input library preparation",
               product="Input DNA library preparation; chemistry and internal handoff unresolved")
    else:
        x = prepare_epignome(g, key, x, selected)
    return qc(g, key, x)


def graph_for_target(target='5fC'):
    if target not in {'5fC','5caC'}:raise ValueError('Actual2015sourcefCorcaCchannelrequired')
    g=ProtocolGraph('DIP-CAB-seq2015 — '+target+' selectedchannel',authority=SOURCE,representation='published_instance')
    x=g.input('genomic', 'Representative Tdg fl/fl mouse embryonic stem-cell genomic DNA',
              K.MOLECULAR, primary=True)
    # Four parallel physical IP preparations, subsequently combined as printed.
    parts=[g.product('ip_'+str(i),'SourceoneoffourparallelIPallocations;amountnotinvented',K.MOLECULAR) for i in range(4)];g.react('allocate_ip','Divide the sheared DNA among four parallel immunoprecipitations',S.SPLIT,((x,R.TEMPLATE),),parts)
    recovered=[]
    for i,x in enumerate(parts):
        k = 'ip' + str(i)
        ip_source = 'Published DIP-CAB-seq Supplementary Methods, pp. S3 and S6'
        antibody_label = ('Anti-5fC antibody (Active Motif)' if target == '5fC'
                          else 'Anti-5caC antiserum from Yi Zhang')
        ab = g.input(k + '_antibody', antibody_label, K.MOLECULAR, source=ip_source)
        ip_buffer = g.input(k + '_binding_buffer', '1× IP buffer: 10 mM sodium phosphate pH 7.0, 140 mM NaCl, 0.05% Triton X-100, 4 °C, 4 h',
                            K.CONDITION, source=ip_source)
        mix = g.product(k + '_complex', 'Antibody–DNA complexes plus free DNA and antibody',
                        K.MOLECULAR)
        g.react(k + '_bind', 'Bind target-containing DNA with the antibody',
                S.BINDING, ((x, R.TEMPLATE), (ab, R.STRUCTURAL), (ip_buffer, R.CONDITION)),
                (mix,), source=ip_source)
        beads = g.input(k + '_beads', 'Separate prewashed Invitrogen Protein G Dynabead addition',
                        K.SELECTION, source=ip_source)
        g.declare_reviewed_scope((ip_buffer.id,), ip_source)
        bound=g.product(k+'_bound','Sourcebead-associatedantibodyDNA with nonspecificcarryover',K.MOLECULAR);flow=g.product(k+'_flow','SourcephysicalunboundIPfraction',K.WASTE);g.react(k+'_capture','Capture antibody–DNA complexes on Protein G beads',S.AFFINITY_CAPTURE,((mix,R.TEMPLATE),(beads,R.SELECTION)),(bound,flow));g.discard(flow,'Sourceenrichedfractionselected,noperfectantibodyspecificityassumed.')
        y=cleanup(g,k+'_wash',bound,'Wash away unbound DNA','Three 1 ml IP-buffer washes, then three with IP buffer + 150 mM NaCl')
        y=op(g,k+'_pk',y,'Digest the antibody and bead proteins',S.DEPROTEINIZATION,reagent='Proteinase K, 55 °C, 2 h',catalyst=True,product='IPDNA plus proteolytic fragments/beads/remnants until extraction')
        aqueous = cleanup(g, k+'_organic', y, 'Recover aqueous DNA after phenol/chloroform extraction')
        recovered.append(cleanup(g, k+'_precipitate', aqueous, 'Recover IP DNA by ethanol precipitation'))
    combined=g.product('combined','Combined fourIPrecoveries,unquantifiednativecytosines and molecularcarryover',K.MOLECULAR);g.react('combine','Combine the four enriched DNA recoveries',S.POOL,tuple((x,R.TEMPLATE) for x in recovered),(combined,))
    control=g.product('bs_input','Sourcehalf pooledIPfortraditionalBS',K.MOLECULAR);cab=g.product('cab_input','Sourceotherhalf pooledIPforCAB',K.MOLECULAR);g.react('divide','Divide the enriched DNA into two halves',S.SPLIT,((combined,R.TEMPLATE),),(control,cab))
    if target=='5fC':cab=op(g,'protect',cab,'Protect 5fC as its O-ethyloxime',S.CHEMICAL_CONVERSION,reagent='10 mM O-ethylhydroxylamine, 100 mM MES pH 5.0, 37 °C, 4 h',product='Selected5fCprotectionadductclasses plus unprotectedDNA/othernativebases/reactioncompanions;noquantitativeyield claim',state=scene('Protected 5fC adduct class and other DNA; recovery unassigned'))
    else:
        cab=op(g,'activate',cab,'Activate 5caC carboxyl groups',S.CHEMICAL_CONVERSION,reagent='20 mM NHS, 2 mM EDC, 75 mM MES pH 5.0, 37 °C, 0.5 h',product='Selectedactivated5caCclasses plus unreactedDNA/EDC/NHS/reactioncompanions',state=scene('Activated 5caC and other DNA retained across buffer exchange'))
        cab=cleanup(g,'exchange',cab,'Exchange the activated DNA into 100 mM sodium phosphate pH 7.5, 150 mM NaCl')
        cab=op(g,'protect',cab,'Protect activated 5caC as an azide-bearing amide',S.CHEMICAL_CONVERSION,reagent='10 mM (4-aminomethyl)benzylazide, 37 °C, 1 h',product='Selected5caCprotectionconjugateclasses plus unprotectedDNA/nativeotherbases and reagents; no click-biotin capture invented',state=scene('Protected 5caC conjugate class and other DNA; recovery unassigned'))
    cab=cleanup(g,'protect_cleanup',cab,'Recover the protected DNA on a Zymo DNA Clean & Concentrator column')
    control=op(g,'traditional_bs',control,'Deaminate unprotected cytosines with bisulfite',S.CHEMICAL_CONVERSION,reagent='MethylCode bisulfite conversion kit, manufacturer program',product='SelectedunprotectedC/fC/caC→U DNAclasses plus retained/unconvertednativebases/degradationremnants; exactkitfatesunassembled')
    cab=op(g,'cab_bs',cab,'Deaminate unprotected cytosines in the protected half',S.CHEMICAL_CONVERSION,reagent='MethylCode bisulfite conversion kit'+(', thermal program run twice' if target=='5fC' else ', manufacturer program'),product='ProtectedtargetC-retaining classes plus unprotected/deaminatedU-DNA/degradationremnants; chemicaladductnotrawreportedTcall')
    # Source50ng allocation after each bisulfite treatment; no discarded remainder invented.
    libraries=[]
    for key, treated in (('bs', control), ('cab', cab)):
        selected = SelectedCytosine(target, protected=key == 'cab')
        used = g.product(key + '_50ng', 'Selected bisulfite-treated DNA', K.MOLECULAR,
                         state=treated_strand(selected), inferred=True)
        rest = g.product(key + '_remainder', 'Treated DNA outside the library aliquot', K.MOLECULAR)
        g.react(key + '_allocate', 'Allocate treated DNA to library preparation', S.SPLIT,
                ((treated, R.TEMPLATE),), (used, rest))
        g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                                 'The remainder’s subsequent fate is unassigned.'))
        libraries.append(make_lib(g, key, used, selected))
    inp=g.input('matched_input','Sourcegenotype-matchedNONENRICHEDgenomicDNAcontrol, independentstock;notIPflowthrough',K.MOLECULAR);libraries.append(make_lib(g,'input',inp))
    others = g.input('other_libraries', 'Other study libraries and biological replicates', K.LIBRARY)
    pool_view = Scene()
    for arm, library in zip(('BS', 'CAB'), libraries[:2]):
        top, bottom = (library.state.strands[name] for name in ('top', 'bottom'))
        label = f'INFERRED — representative {arm} library duplex'
        pool_view.strand(arm, top.segs, label=label)
        pool_view.anneal(arm + ' complement', bottom.segs, to=arm,
                         pair=(bottom.segs[-1].name, top.segs[0].name), label=label)
    pool_view.blank('CAB')
    pool_view.note('CAB complement', 'The independent nonenriched input library and other study '
                   'libraries also enter the pool. Their individual structures remain open.')
    pool = g.product('pooled_library', 'Pool of separate physical DNA libraries',
                     K.LIBRARY, state=pool_view)
    g.react('pool', 'Pool the independently prepared sequencing libraries', S.POOL,
            tuple((library, R.TEMPLATE) for library in [libraries[1], libraries[0], libraries[2], others]),
            (pool,), changes_molecule=False)
    g.declare_reviewed_scope(('pool', pool.id, others.id),
                             'Published DIP-CAB-seq Supplementary Methods pp. S6–S7')
    run_source = 'Published DIP-CAB-seq Supplementary Methods pp. S6–S7'
    instrument = g.input('hiscan', 'Supplement reports Illumina HiScan with a rapid two-lane flow cell',
                         K.CONDITION, source=run_source)
    sequencing_kit = g.input('truseq_sbs', 'Illumina TruSeq SBS kit v3-HS',
                             K.CONDITION, source=run_source)
    submitted = g.product('submitted_library', 'Pooled libraries at single-read acquisition',
                          K.LIBRARY, state=pool.state)
    g.react('submit_pool', 'Submit the retained library pool for single-read acquisition',
            S.GENERIC, ((pool, R.TEMPLATE), (instrument, R.CONDITION),
                        (sequencing_kit, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, sequencing_kit.id, 'submit_pool', submitted.id),
                             run_source)
    run_limit = ("The supplement reports HiScan with TruSeq SBS v3-HS. The Read 1 and index "
                 "primer sites are inferred from the kit guide; whether an index read was "
                 "acquired, and which index, is not reported.")
    if target == '5fC':
        run_limit += (" The matched Tdg fl/fl 5fC deposits list HiSeq 2500 and store "
                      "one 100-base read each.")
    g.sequence(submitted, SequencingPlan(
        library=Construct(libraries[1].state.strands['top'].segs,
                          name='Representative protected library in Read 1 orientation'),
        primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['I1']),
        acquired_roles=("Read 1",),
        unassigned_roles=("Index 1 (i7)",),
        read_lengths={"Read 1": 100},
        read_uses={"Read 1": "include", "Index 1 (i7)": "demultiplex"},
        deposited_reads=tuple(DepositedReadLayout(
            run, (("Read 1", 100),), f"https://www.ncbi.nlm.nih.gov/sra/{run}"
        ) for run in REFERENCE_5FC_RUNS) if target == '5fC' else (),
        limitation=run_limit,
    ))
    immunoprecipitation = ('Published DIP-CAB-seq Supplementary Methods, pp. S3–S4 '
                            'antibody assay and p. S6 genomic application; Figure S1A.')
    for number in range(4):
        prefix = f'ip{number}'
        g.declare_reviewed_scope(
            tuple(prefix + suffix for suffix in (
                '_antibody', '_bind', '_beads', '_capture', '_wash_condition',
                '_wash', '_pk_stock', '_pk', '_organic_condition', '_organic',
                '_precipitate_condition', '_precipitate')),
            immunoprecipitation)
    g.declare_reviewed_scope(('genomic', 'allocate_ip', 'combine', 'divide'), immunoprecipitation)
    conversion = ('Published DIP-CAB-seq Supplementary Methods, p. S4 Selective '
                  'Protection and Sodium Bisulfite Treatment and Figure S1A. '
                  'The named MethylCode stock and study exceptions are supported. '
                  'Complete reagent formulation and molecular conversion remain open.')
    g.declare_reviewed_scope(
        ('protect_stock', 'protect', 'protect_cleanup_condition', 'protect_cleanup',
         'traditional_bs_stock', 'traditional_bs', 'cab_bs_stock', 'cab_bs'), conversion)
    if target == '5caC':
        g.declare_reviewed_scope(('activate_stock', 'activate', 'exchange_condition', 'exchange'),
                                 conversion)
    g.declare_reviewed_scope(
        ('bs_allocate', 'cab_allocate', 'matched_input', 'input_kit', 'input_kit_stock'),
        'Published DIP-CAB-seq Supplementary Methods, pp. S6–S7, genomic DNA '
        'library preparation. The genotype-matched nonenriched input is separately prepared.')
    g.add_source_item(SourceItem(
        'historical_oligos', 'Ordered EpiGnome oligos and occupied study-specific contacts',
        'Supplementary Methods pp. S6–S7 name EpiGnome. Illumina 15066014 Rev A Figure 4 '
        'establishes the kit-family completed arms. The historical stock and index remain open.'))
    g.add_source_item(SourceItem(
        'input_library_geometry', 'Native nonenriched input library preparation',
        'Supplementary Methods p. S7 specifies a genotype-matched nonenriched library. '
        'Its substrate-to-library contacts remain unassigned.'))
    g.add_source_item(SourceItem(
        'procedural_originals', 'Cited CAB-seq and historical MethylCode originals',
        'Published Figure 1A and Supplementary Methods p. S4. The applicable historical '
        'reagent and protection procedure details remain open.'))
    g.annotate(SourceDiscrepancy(
        target='submit_pool', title='Sequencing instrument',
        claims=(SourceClaim('Published Supplementary Methods p. S7',
                            'Libraries sequenced on rapid two-lane flow cells on an Illumina HiScan platform.'),
                SourceClaim('GEO GSE56429 and SRA SRX506358/SRX506359',
                            'Instrument model Illumina HiSeq 2500.')),
        model_choice='The model keeps the supplement wording and records the deposit instrument; '
                     'neither changes the library or the 100-base single read.',
        evidence='Rapid two-lane flow cells are a HiSeq 2500 run mode, which supports the deposit record.',
        uncertainty='Which instrument name is correct for each library is not stated elsewhere.'))
    # 2026-12-21 wave-4 review: the published article (PMC4349244) is a Letter whose methods are
    # all in the published Supplementary Information, which was reread in full.
    g.cover_source_item(SourceCoverage(
        'historical_oligos', 'modelled', 'cab_pcr',
        'Standard Illumina chemistry under the 2026-12-20 rule: the TruSeq DNA Methylation guide '
        '15066014 Rev A prints the final library (Figure 4) and the Index PCR Primer family (p. 17). '
        'Forward primer extent, tag lengths and the study index stay labelled as open.'))
    g.cover_source_item(SourceCoverage(
        'input_library_geometry', 'modelled', 'input_kit',
        'Supplementary Methods p. S7 states only that genotype-matched nonenriched input libraries '
        'were generated and sequenced. GEO GSE56429 deposits the eight DIP and protected samples '
        'but no input. The graph keeps that library as an unresolved preparation in the pool.'))
    g.cover_source_item(SourceCoverage(
        'procedural_originals', 'not applicable', '',
        'The main text cites the CAB-seq papers (refs 10 and 13) as prior demonstrations of the '
        'approach. The Supplementary Methods (p. S4) print the complete protection reactions and the '
        'one exception to the MethylCode instructions (thermal program run twice for 5fC), so those '
        'citations carry attribution, not delegated procedure. MethylCode bisulfite conversion is '
        'standard vendor chemistry drawn as C/5fC/5caC to U deamination only.'))
    return g

def protocol_graph():return graph_for_target()
PAGE_FILE = 'dip-cab-seq-5fc-5cac.html'
TITLE = 'DIP-CAB-seq (5fC/5caC)'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph()
    cab = workflow_from_protocol_graph(graph, 'cab_amplified', stop_steps={'cab_allocate'})
    bs = workflow_from_protocol_graph(graph, 'bs_amplified', stop_steps={'bs_allocate'})
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    readout = SequencingReadout(
        'submitted_library',
        note=('Single 100-base reads from the protected (CAB) and ordinary bisulfite libraries are '
              'aligned to mouse mm9 with Bismark. At each CpG the two libraries are compared: a '
              'cytosine that stays C in the protected library but reads as T after ordinary '
              'bisulfite marks 5fC (or 5caC in the parallel channel). INFERRED — the adapter arms '
              'and primer sites follow Figure 4 of the Illumina TruSeq DNA Methylation (EpiGnome) '
              'guide. The libraries were pooled, so an index was probably read, but the study does '
              'not report it.'),
        caption='INFERRED — protected 5fC library in Read 1 orientation, from the kit guide Figure 4',
    )
    return "\n".join((
        head(TITLE), f'<main class="wrap"{complete}><h1>{TITLE}</h1>',
        '<p><a href="01_chemistry.html">Research notes</a></p>',
        '<p>DIP-CAB-seq first enriches 5fC- or 5caC-containing mouse ES-cell DNA by antibody '
        'pull-down. Half of the enriched DNA is chemically protected at the target base and '
        'then bisulfite-converted; the other half is bisulfite-converted without protection. '
        'Protected targets stay C while unprotected targets and ordinary cytosines become U. '
        'Each treated half is made into a library with the EpiGnome kit. The page follows the '
        'Tdg fl/fl 5fC channel. <a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        info('INFERRED — the EpiGnome tags, PCR primers and library ends are drawn from the '
             'Illumina TruSeq DNA Methylation guide (15066014 Rev A), which prints the finished '
             'library and the Index PCR Primer. Only the 12 bases shared by both adapter ends are '
             'drawn on the tags; the full tag lengths and the study index are not printed. '
             'The bisulfite-treated DNA is a representative selected molecule.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From protected, bisulfite-treated DNA to the library</h2>', workflow_panel(cab),
        '<details><summary>Ordinary bisulfite comparison library</summary>', workflow_panel(bs),
        '</details>',
        '<details><summary>Full 5fC preparation: immunoprecipitation, protection, bisulfite and pooling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_library')),
        '</details>',
        readout.render(graph),
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    import seqprimers as sp
    from storage import sources_root
    c=Check()
    for target in ('5fC','5caC'):
        x=SelectedCytosine(target);p=x.install_protection();c(target+'physicalUversusreferenceT',(x.selected_bs_base(),x.selected_reference_call(),x.selected_first_copy()),('U','T','A'));c(target+'protectedclassCbutcopyG',(p.selected_bs_base(),p.selected_reference_call(),p.selected_first_copy()),('C','C','G'))
    g=protocol_graph();h=graph_for_target('5caC');c('ActualfourparallelIPbeforepool',len(g.steps['combine'].inputs),4)
    c('CABandBSareindependenthalves',tuple(g.steps['divide'].outputs),('bs_input','cab_input'))
    c('caCactivationprecedestagafterphysicalexchange',h.steps['protect'].inputs[0].material,'exchange_kept')
    c('Protectiondebrisremovedonlyphysicalcleanup',g.steps['protect_cleanup'].inputs[0].material,'protect_product')
    c('InputcontrolisnotIPflowthrough',g.steps['input_kit'].inputs[0].material,'matched_input')
    c('UnusedtreatedDNAretainedunresolved',g.terminals['cab_remainder'].disposition,Disposition.UNRESOLVED)
    c("Library PCR attaches to the actual di-tagged precursor",
      g.steps["cab_pcr"].geometry.template is g.materials["cab_tagged"].state, True)
    c("Traditional BS and CAB each copy their own treated DNA aliquot",
      tuple(g.steps[key + "_random_copy"].inputs[0].material for key in ("bs", "cab")),
      ("bs_50ng", "cab_50ng"))
    for arm, call in (("bs", "T"), ("cab", "C")):
        retained = g.materials[arm + "_amplified"].state
        top = retained.strands["top"].segs
        read1 = sp.locate(Construct(top), sp.TRUSEQ["R1"])
        c(arm + " Read 1 copies the first-synthesis strand", read1.strand, "bottom")
        c(arm + " Read 1 points to the selected base call", top[2].top, call)
    c('Acquisition retains both modeled duplexes as independent pool members',
      tuple((name, strand.partner) for name, strand in g.materials['submitted_library'].state.strands.items()),
      (('BS', None), ('BS complement', 'BS'), ('CAB', None), ('CAB complement', 'CAB')))
    c('Both channels are publishable after the wave-4 source review',
      (g.publication_problems(), h.publication_problems()), ([], []))
    c('Finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    src=Source(sources_root()/'dip-cab-seq-5fc-5cac__10.1038+cr.2015.5'/'source_pdf_49222db245fceaa530e3.pdf.txt','get_sources --slugs dip-cab-seq-5fc-5cac__10.1038+cr.2015.5')
    if have(c,src,label='publishedchemistrySI'):
        t=src.path.read_text();c('SourceactualNGSlibrarynotSangervalidation','EpiGnome Methyl-Seq kit' in t and 'Single-read 100-bp' in t and 'divided into two halves' in t,True)
    c.report()
if __name__=='__main__':selftest()
