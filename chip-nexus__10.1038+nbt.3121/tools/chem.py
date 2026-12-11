"""ChIP-nexus library preparation from the published bead-bound chromatin handoff."""
from dataclasses import dataclass, replace
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, duplex_rows, panel, protocol_graph_panels
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from protocol_views import deposited_read_layouts
from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry, circularize_ssdna
from pcr import PCRGeometry, PCRPrimer, PrimerExtension

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)),(out,),**kw);return out

def cleanup(g,key,x,label,*,state=None,condition=None):
    stock=g.input(key+'_condition',condition or label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out




import illumina as il
import seqprimers as sp
from page import head, caveat

PAGE_FILE = "chip-nexus.html"
TITLE = "ChIP-nexus"
READ_PRIMERS = (sp.TRUSEQ["R1"],)
K562_DEPOSITS = (
    DepositedReadLayout('SRR1175702', (('Read 1', 51),),
                        'https://www.ncbi.nlm.nih.gov/sra/SRX475444'),
    DepositedReadLayout('SRR1175703', (('Read 1', 51),),
                        'https://www.ncbi.nlm.nih.gov/sra/SRX475445'),
)
READ_LENGTHS = {"Read 1": 50}
from chemdraw import Construct,feature,revcomp
SOURCE='PublishedMOESM434 SupplementaryProtocol1 December2014 PartsC–E/oligotable(originalp17rendered),DOI10.1038/nbt.3121. AssociatedAMNIHMS647911 Methodsqualifiedcomparison;not2019/2021updatedprotocol.'
U='GATCGGAAGAGCACACGTCTGGATCCACGACGCTCTTCC'
B_FIXED='AGATCGGAAGAGCGTCGTGGATCCAGACGTGTGCTCTTCCGATCT'
CUT='GAAGAGCGTCGTGGATCCAGACGTG'
UMI=feature('nexus.umi','umi','random',note='Source5randomnucleotides;adjacentfixedTCAGnotUMI.')
INDEX=feature('nexus.i7','sample_index','fixed',note='PublishedB01componentCGTGATinPCRprimer;tablelabelATCACGoppositeorientation;notastudysampleassignment.')
@dataclass(frozen=True)
class PSPrimer:
    sequence:str
    bond:int
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGT') or self.bond!=len(self.sequence)-2:raise ValueError('SourceonephosphorothioatebondbeforeterminalTrequired')
        if self.sequence[-1]!='T':raise ValueError('TerminalsourceTmustremainactualnucleotide')
    @property
    def extendable_3oh(self):return True
    @property
    def written(self):return self.sequence[:self.bond+1]+'*'+self.sequence[self.bond+1:]
def read_prefix_for_selected_umi(umi):
    if len(umi)!=5 or set(umi)-set('ACGT'):raise ValueError('Explicitselected5ntadapterUMIrequired')
    return revcomp(umi)+'CTGA'
def adapter_b():
    sc=Scene();sc.strand('b',[Segment('sourcefixedanchor','TCAG'),Segment('sourceUMI','N'*5,feature=UMI),Segment('sourceBbody',B_FIXED)],mod5='P');return sc
def adapter_u():
    sc=Scene();sc.strand('u',[Segment('sourceU',U)],mod5='P');return sc
def adapter_duplex():
    sc=Scene();sc.strand('u',[Segment('sourceU',U)],mod5='P')
    sc.anneal('b',[Segment('sourcefixedanchor','TCAG'),Segment('sourceUMI','N'*5,feature=UMI),Segment('source5primeextension','AGATC'),Segment('sourcepairedcore',revcomp(U)),Segment('source3primeT','T')],to='u',pair=('sourcepairedcore','sourceU'),mod5='P')
    sc.ligation_end('b','source3primeT',kind='cohesive',polarity='3-prime',owner='adapter');return sc
def adapter_ligated_end(substrate, adapter):
    """Selected sealed end before copying the B-strand overhang."""
    *genomic, tail = substrate.strands['top'].segs
    adapter_u = list(adapter.strands['u'].segs)
    adapter_b = list(adapter.strands['b'].segs)
    sc = Scene()
    sc.strand('u-bearing DNA', [*genomic, tail, *adapter_u], label='INFERRED — U-bearing genomic strand')
    sc.anneal('b-bearing DNA', [*adapter_b, *complement_segments(genomic)],
              to='u-bearing DNA', pair=('sourcepairedcore', 'sourceU'), mod5='P',
              label='INFERRED — B-bearing genomic strand')
    sc.junction('u-bearing DNA', tail.name, adapter_u[0].name, 'local genomic-to-adapter join')
    sc.note('u-bearing DNA', 'The joined end contains the paired genomic A and adapter T. '
            'The B-strand 5′ UMI and fixed sequence remain unpaired until fill-in.')
    return sc


def reverse_primer():return Construct([Segment('sourceP7',il.P7),Segment('sourceB01physicalindex','CGTGAT',feature=INDEX),Segment('sourceannealingarm',il.TRUSEQ_READ2)])
def selected_relinearization(sealed):
    """Carry the selected ligated strand through fill, closure and BamHI cleavage."""
    *genomic, tail, u_strand = sealed.strands["u-bearing DNA"].segs
    anchor, umi, extension, *_ = sealed.strands["b-bearing DNA"].segs
    fill = tuple(complement_segments([anchor, umi, extension]))
    filled = Construct([*genomic, tail, u_strand, *fill],
                       name="Representative filled single strand")
    stop = Segment("retained 5′ stop base", "X", placeholder=True, inferred=True)
    insert = (stop, *genomic)
    u_sequence = u_strand.top
    site = u_sequence.index("GGATCC")
    cut = site + 1
    window = revcomp(CUT)
    start = u_sequence.index(window)
    if not start <= site < site + 6 <= start + len(window):
        raise ValueError("the printed cut oligo must cover the whole BamHI recognition site")
    before = Segment("adapter before the cut window", u_sequence[:start])
    binding = Segment("BamHI cut window", u_sequence[start:start + len(window)])
    after = Segment("adapter after the cut window", u_sequence[start + len(window):])
    precursor = Construct([*insert, tail, before, binding, after, *fill],
                          name="Representative strand with a resection boundary")
    circle = circularize_ssdna(precursor, five_prime_phosphate=True)

    hybrid = Scene()
    hybrid.strand("circle window", [binding], label="Local window of the filled circle")
    hybrid.anneal("cut oligo", [Segment("Nex_cut_BamHI", CUT)], to="circle window",
                  pair=("Nex_cut_BamHI", binding.name))
    hybrid.note("circle window", "BamHI cleaves the retained strand at G^GATCC.")

    opened = Construct([Segment("adapter after BamHI cleavage", u_sequence[cut:]), *fill,
                        *insert, tail, Segment("adapter before BamHI cleavage", u_sequence[:cut])],
                       name="Representative BamHI-opened library strand")
    cut_at = sum(len(part) for part in insert) + len(tail.top) + cut
    if opened.top() != precursor.top()[cut_at:] + precursor.top()[:cut_at]:
        raise ValueError("opening must rotate the entire retained strand at the BamHI cut")
    features = precursor.feature_axis()
    if opened.feature_axis() != features[cut_at:] + features[:cut_at]:
        raise ValueError("opening must retain identifier positions across the BamHI cut")
    return filled, precursor, circle, hybrid, opened


def library_pcr_geometry(opened):
    """Check PCR pairing for a representative selected relinearized product."""
    f = il.NEBNEXT_UNIVERSAL_PRIMER
    r = reverse_primer()
    # The first B01 copy pairs to the adapter remnant and the inferred retained dA.
    # U contributes 21 bases on this end (through the G of the BamHI site).
    remnant = next(s for s in opened if s.name == "adapter before BamHI cleavage")
    reverse_nt = len(remnant.top) + 1
    first_copy = PrimerExtension(
        opened, r, reverse_nt,
        "INFERRED: the B01 footprint includes the retained genomic-side dA at its 3′ end.",
    )
    duplex = first_copy.product("Representative completed PCR duplex")
    # Use the first copy as the top strand, so B01 is forward in this orientation.
    universal_nt = len(next(iter(opened)).top.removeprefix("GATC")) + len(revcomp("AGATC"))
    geometry = PCRGeometry.exact(
        duplex, PCRPrimer("B01", r.top(), anneal_nt=len(r)),
        PCRPrimer("Universal", f, anneal_nt=universal_nt),
        statement="Representative B01 first copy and reciprocal universal-primer site. "
                  "Genomic sequence and alternative occupied ends remain open.",
    )
    product = PrimerExtension(
        duplex, Construct([Segment("universal PCR primer", f)]), universal_nt,
        "Representative reciprocal copy within the same PCR.",
    ).product("Representative indexed library copy")
    return first_copy, geometry, product


def protocol_graph():
    g=ProtocolGraph('ChIP-nexus — published2014detailedprotocol/B01component',authority=SOURCE,representation='published_instance')
    x=g.input('chromatin','SourcecrosslinkedchromatinimmunoprecipitatedonDynabeads;PartA/Bcell/antibodycontextunassigned',K.MOLECULAR,primary=True)
    x=cleanup(g,'initial_wash',x,'SourcewashA/B/C/D/TrispH7.5;retainedbeads')
    fragment = Construct([Segment('genomic fragment', 'XXX...XXX', placeholder=True)])
    blunt = Scene.duplex(list(fragment), label='INFERRED blunt chromatin DNA')
    x = op(g, 'end_repair', x, 'INFERRED — end-repair the genomic duplex', S.END_REPAIR,
           reagent='Published Part C T4 DNA polymerase, Klenow and T4 PNK mixture',
           catalyst=True, state=blunt)
    x = cleanup(g, 'wash_repair', x, 'Wash after end repair', state=x.state)
    tailed = dA_tailed_scene(EndPreparedDuplex(fragment, five_prime_phosphate=None),
                             label='INFERRED dA-tailed genomic duplex')
    x = op(g, 'a_tail', x, 'INFERRED — add a 3′ dA at each end of the genomic duplex',
           S.TAILING, reagent='Published Part C exonuclease-minus Klenow and dATP',
           catalyst=True, state=tailed)
    x = cleanup(g, 'wash_tail', x, 'Wash after dA-tailing', state=x.state)
    u=g.input('adapter_u','SourceNexadapterUBamHI5phosphate',K.OLIGO,state=adapter_u());b=g.input('adapter_b','SourceNexadapterBN5BamHI5phosphate/5randomUMI',K.OLIGO,state=adapter_b())
    duplex=g.product('adapter','SourcepairedNexadapterwith5primebarcodeoverhangand3primeT',K.MOLECULAR,state=adapter_duplex());g.react('anneal_adapter','Source95C5mincoolto25C/hold30min',S.HYBRIDIZATION,((u,R.TEMPLATE),(b,R.STRUCTURAL)),(duplex,))
    adapter_source = 'Published Supplementary Protocol 1, Part C: Nexus adapter ligation; preparatory oligo instructions'
    dilution = g.input('adapter_diluent', 'Diluent for the 1:50 Nexus adapter working stock',
                        K.CONDITION, source=adapter_source)
    working_stock = g.product('working_adapter', '1 µM annealed Nexus adapter working stock',
                              K.ADAPTER, state=duplex.state)
    g.react('dilute_adapter', 'Dilute the annealed Nexus adapter to working concentration',
            S.GENERIC, ((duplex, R.TEMPLATE), (dilution, R.CONDITION)), (working_stock,),
            changes_molecule=False, source=adapter_source)
    adapter_input = g.product('adapter_aliquot', '1 µL of 1 µM Nexus adapter for the ligation mix',
                              K.ADAPTER, state=working_stock.state)
    remainder = g.product('adapter_remainder', 'Working stock outside the selected aliquot',
                           K.ADAPTER, state=working_stock.state)
    g.react('allocate_adapter', 'Select the Nexus adapter aliquot for the ligation mix',
            S.SPLIT, ((working_stock, R.TEMPLATE),), (adapter_input, remainder),
            changes_molecule=False, source=adapter_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Amount and handling of untransferred working stock are unassigned.'))
    g.declare_reviewed_scope(('adapter_diluent', 'dilute_adapter', 'allocate_adapter'), adapter_source)
    lig = g.input('ligase', 'Source Quick T4 ligase, 25 °C for 60 min', K.CATALYST)
    ligated_view = adapter_ligated_end(x.state, adapter_input.state)
    y = g.product('ligated', 'Selected ligated genomic end plus reaction companions',
                  K.MOLECULAR, state=ligated_view, inferred=True)
    ready = deepcopy(adapter_input.state)
    receiving_strand = x.state.strands["top"]
    receiving_tip = receiving_strand.segs[-1].name
    ready.anneal("prepared DNA", receiving_strand.segs, mod5=receiving_strand.mod5,
                 to="b", pair=(receiving_tip, "source3primeT"),
                 label="INFERRED genomic end from the retained wash fraction")
    donor_contact, = ready.overhangs
    recipient_contact = ready.ligation_end("prepared DNA", receiving_tip, kind="cohesive",
                                           polarity="3-prime", owner="substrate")
    geom = AdapterLigationGeometry.known(
        "cohesive", ready, contact_pairs=((donor_contact, recipient_contact),),
        statement="The printed B-strand 3′ dT pairs to the inferred dA in the retained "
                  "recipient. The displayed seal links that genomic strand to the opposing adapter U strand.",
    )
    g.react('adapter_ligate', 'INFERRED — join the Nexus adapter to one dA-tailed end',
            S.LIGATION, ((x, R.TEMPLATE), (adapter_input, R.STRUCTURAL), (lig, R.CATALYST)),
            (y,), geometry=geom, source=adapter_source)
    x = cleanup(g, 'wash_ligate', y, 'Wash A–D and Tris pH 8 after ligation',
                state=y.state)
    filled_strand, precursor, circle, bound_window, linearized = selected_relinearization(x.state)
    source_fill = 'Published Supplementary Protocol 1, Part C: 5′ overhang fill-in'
    polymerase = g.input('fill_stock', 'Source exonuclease-minus Klenow', K.CATALYST)
    bases = g.input('fill_nts', 'Source dNTP substrates for copying the adapter overhang', K.MOLECULAR)
    buffer = g.input('fill_buffer', 'Source NEB Buffer 2 and water', K.CONDITION)
    filled = g.product('fill_product', 'Selected filled adapter-bearing strand and reaction companions',
                       K.MOLECULAR, state=filled_strand, inferred=True)
    g.react('fill', 'INFERRED — fill the 5′ adapter overhang on the ligated preparation',
            S.EXTENSION, ((x, R.TEMPLATE), (polymerase, R.CATALYST), (bases, R.STRUCTURAL),
                          (buffer, R.CONDITION)), (filled,), source=source_fill)
    x = cleanup(g, 'wash_fill', filled, 'Source A–D and Tris washes after fill-in', state=filled.state)
    trim_source = 'He et al., published Supplementary Protocol 1, Part C: 5′ end trim'
    trim_enzyme = g.input('trim_stock', 'T4 DNA polymerase for end trimming', K.CATALYST,
                          source=trim_source)
    trim_nucleotides = g.input('trim_nts', 'dNTPs in the source end-trim mix',
                               K.MOLECULAR, source=trim_source)
    trim_buffer = g.input('trim_buffer', 'NEB Buffer 2 and water in the end-trim mix',
                          K.CONDITION, source=trim_source)
    trimmed = g.product('trim_product', 'End-trimmed bead-associated DNA and reaction companions',
                        K.MOLECULAR)
    g.react('trim', 'Trim filled DNA ends with the T4 DNA polymerase mix', S.DIGESTION,
            ((x, R.TEMPLATE), (trim_enzyme, R.CATALYST), (trim_nucleotides, R.STRUCTURAL),
             (trim_buffer, R.CONDITION)), (trimmed,), source=trim_source,
            reason='The source defines a separate end treatment. The precise trimmed strand '
                   'boundary on the retained preparation remains unassigned.')
    x = cleanup(g, 'wash_trim', trimmed, 'Wash A–D and Tris after end trimming')
    g.declare_reviewed_scope(('trim_stock', 'trim_nts', 'trim_buffer', 'trim', 'wash_trim_condition', 'wash_trim'),
                             trim_source)
    protected = Scene()
    protected.strand('retained library strand', list(precursor),
                     label='INFERRED selected strand after resection to a crosslink boundary')
    protected.mark('retained library strand', 'retained 5′ stop base', 'Unknown stop nucleotide')
    x=op(g,'lambda',x,'Resect eligible DNA 5′ ends with lambda exonuclease',
         S.DIGESTION,reagent='Lambda exonuclease M0262S, DMSO and Triton, 37 °C for 60 min',
         catalyst=True,state=protected,
         product='Selected barrier-limited strand and additional DNA and digestion products')
    x=cleanup(g,'wash_lambda',x,'Wash A–D and Tris after lambda exonuclease',state=protected)
    x=op(g,'recj',x,'Apply RecJf to accessible single-stranded DNA',
         S.DIGESTION,reagent='RecJf M0264L, DMSO and Triton, 37 °C for 60 min',
         catalyst=True,state=protected,
         product='Selected retained library strand and single-stranded digestion products')
    x=cleanup(g,'wash_recj',x,'Wash the bead-associated preparation three times in RIPA',state=protected)
    g.declare_reviewed_scope(('lambda_stock','lambda','recj_stock','recj'),
                             'Published Supplementary Protocol 1 Part C and main Figure 1a; '
                             'NEB M0262 and M0264 enzyme specificity.')
    x=op(g,'elution',x,'Sourceelutionbuffer65C20min',S.EXTRACTION,
         state=protected,product='SourceelutedDNA/protein/RNA/reagentsplusbeadsuntilsupernatantcollection')
    x=cleanup(g,'collect_supernatant',x,'Sourcespin1minandtransfer100ulsupernatantinto100ulTE',
              state=protected)
    x=op(g,'reverse_crosslink',x,'Reverse the chromatin crosslinks',S.CHEMICAL_CONVERSION,
         reagent='65 °C for 6 h', state=protected,product='DNA/RNA/protein/remnantmixture;noRNAorproteinclearanceasserted')
    x=op(g,'rnase',x,'Digest RNA with RNase A',S.DIGESTION,reagent='RNase A at 37 °C for 2 h',catalyst=True,
         state=protected,product='DNAplusdigestedRNAproducts/proteins/reagentsuntilphenolworkup')
    x=op(g,'pk',x,'Digest protein with proteinase K',S.DEPROTEINIZATION,reagent='Proteinase K at 55 °C for 2 h',catalyst=True,
         state=protected)
    x=cleanup(g,'phenol',x,'Sourcephenolthenphenol/chloroform/IAAextraction',state=protected)
    x=cleanup(g,'ethanol',x,'Sourceglycogen/NaOAc/EtOHminus80C2h,pellet/70%wash,resuspend12ul',
              state=protected)
    assay = g.product('qpcr_aliquot', '1 µL analytical qPCR aliquot', K.QC)
    keep = g.product('library_11ul', '11 µL retained DNA for library preparation', K.MOLECULAR, state=protected)
    g.react('allocate_qpcr', 'Separate the qPCR aliquot and retained library DNA', S.SPLIT,
            ((x, R.TEMPLATE),), (assay, keep))
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Analytical material outside the library.'))
    circle_source = 'He et al. published Supplementary Protocol Part E, single-stranded DNA circularization.'
    x = op(g, 'denature', keep, 'Denature the library DNA',
           S.THERMAL_TREATMENT, reagent='95 °C for 5 minutes, then chill on ice', state=precursor,
           product='Selected filled strand plus other denatured material')
    cyclase = g.input('circle_stock', 'CircLigase ssDNA ligase', K.CATALYST, source=circle_source)
    cofactor = g.input('circle_conditions', 'CircLigase buffer, MnCl₂ and water',
                       K.MOLECULAR, source=circle_source)
    atp = g.input('circle_atp', 'ATP for the CircLigase reaction', K.MOLECULAR, source=circle_source)
    mix = g.product('circle_master_mix', 'Prepared 4 µL circularization master mix', K.MOLECULAR)
    g.react('assemble_circle_mix', 'Prepare one circularization master mix', S.GENERIC,
            ((cofactor, R.TEMPLATE), (atp, R.STRUCTURAL), (cyclase, R.CATALYST)),
            (mix,), changes_molecule=False, source=circle_source)
    mixture = g.product('circle_input', 'Denatured library aliquot with circularization mix',
                         K.MOLECULAR, state=x.state)
    activity = g.product('circle_mixed_ligase', 'CircLigase in the same added master mix', K.CATALYST)
    g.react('add_circle_mix', 'Add the 4 µL master mix to the chilled library aliquot', S.GENERIC,
            ((x, R.TEMPLATE), (mix, R.STRUCTURAL)), (mixture, activity),
            changes_molecule=False, source=circle_source)
    circularized = g.product('circle_product', 'Selected circle plus uncircularized DNA and reagents',
                             K.MOLECULAR, state=circle)
    circle_incubation = g.input('circle_incubation', '60 °C for one hour',
                                K.CONDITION, source=circle_source)
    g.react('circle', 'Self-ligate the selected library strand',
            S.CIRCULARIZATION, ((mixture, R.TEMPLATE), (activity, R.CATALYST),
                                (circle_incubation, R.CONDITION)),
            (circularized,), source=circle_source, geometry=CircularizationGeometry.known(
                'single-strand intramolecular ligation',
                statement='Part E directly circularizes denatured ChIP DNA. The drawing follows one filled strand.'))
    g.declare_reviewed_scope((atp.id, 'assemble_circle_mix', 'add_circle_mix', circle_incubation.id), circle_source)
    cut = g.input('cut_oligo', 'Unmodified Nex_cut_BamHI', K.OLIGO,
                  state=Construct([Segment('source cut oligo', CUT)]))
    hybrid = g.product('cut_hybrid', 'Occupied BamHI window plus other reaction material',
                       K.MOLECULAR, state=bound_window)
    g.react('anneal_cut', 'Anneal the cut oligo to restore the duplex BamHI site', S.HYBRIDIZATION,
            ((circularized,R.TEMPLATE), (cut,R.STRUCTURAL)), (hybrid,))
    x = op(g, 'bamhi', hybrid, 'Digest with FastDigest BamHI', S.DIGESTION,
           reagent='Source BamHI preparation', catalyst=True, state=linearized,
           product='Selected relinearized strand plus cut oligo fragments, remaining circles and reagents')
    x = cleanup(g, 'postcut_ethanol', x, 'Precipitate the reopened DNA and retain the pellet', state=x.state)
    x = cleanup(g, 'postcut_wash', x, 'Wash the pellet with cold 70% ethanol and spin', state=x.state)
    water = g.input('postcut_resuspend_stock', 'Water for the published DNA resuspension', K.CONDITION)
    dissolved = g.product('postcut_resuspend_product', 'Redissolved reopened DNA before PCR',
                          K.MOLECULAR, state=x.state)
    g.react('postcut_resuspend', 'Air-dry and resuspend the pellet in water', S.GENERIC,
            ((x, R.TEMPLATE), (water, R.CONDITION)), (dissolved,), changes_molecule=False)
    x = dissolved
    first_extension, pcr_geometry, amplified = library_pcr_geometry(x.state)
    f=g.input('forward','SourceNexprimerUterminalPSbond',K.OLIGO,state=Construct([Segment('sourceprimerU',il.NEBNEXT_UNIVERSAL_PRIMER)]),chemical_state=PSPrimer(il.NEBNEXT_UNIVERSAL_PRIMER,len(il.NEBNEXT_UNIVERSAL_PRIMER)-2));r=g.input('reverse','SourceB01primercomponentterminalPSbond;notstudysampleassignment',K.OLIGO,state=reverse_primer(),chemical_state=PSPrimer(il.P7+'CGTGAT'+il.TRUSEQ_READ2,len(il.P7+'CGTGAT'+il.TRUSEQ_READ2)-2));cat=g.input('phusion','Phusion DNA polymerase',K.CATALYST)
    pcr_source = 'He et al. published Supplementary Protocol, PCR Library amplification'
    buffer = g.input('pcr_phusion_buffer', 'Phusion reaction buffer', K.CONDITION, source=pcr_source)
    nucleotides = g.input('pcr_dntps', 'Separate deoxynucleotide mix for amplification',
                         K.MOLECULAR, source=pcr_source)
    g.declare_reviewed_scope((buffer.id, nucleotides.id), pcr_source)
    pcr_supplies = ((f, R.STRUCTURAL), (r, R.STRUCTURAL), (cat, R.CATALYST),
                    (buffer, R.CONDITION), (nucleotides, R.NUCLEOTIDES))
    first_view = Scene()
    first_view.strand("retained opened strand", x.state.segments,
                      label="Retained BamHI-opened template")
    first_view.strand("new B01 daughter", pcr_geometry.template.segments,
                      label="INFERRED selected B01 first copy")
    first_copy = g.product('pcr_first_copy', 'Same PCR with the selected first daughter and original template',
                           K.MOLECULAR, state=first_view, chemical_state=pcr_geometry.template,
                           source=pcr_source, inferred=True)
    g.react('pcr_initiation', 'INFERRED — make the first B01-primed copy in the PCR',
            S.EXTENSION, ((x, R.TEMPLATE), *pcr_supplies), (first_copy,),
            source=pcr_source, reason=first_extension.statement)
    xout = g.product('pcr_product', 'Amplified copies with unassigned retained reaction components',
                     K.MOLECULAR, state=amplified)
    pcr_cycles = g.input('pcr_cycles', '15–18 cycles in the published program',
                         K.CONDITION, source=pcr_source)
    g.declare_reviewed_scope((pcr_cycles.id,), pcr_source)
    g.react('pcr', 'Amplify in the same Phusion PCR',
            S.PCR, ((first_copy, R.TEMPLATE), *pcr_supplies, (pcr_cycles, R.CONDITION)), (xout,),
            geometry=pcr_geometry, source=pcr_source)
    selected_gel = cleanup(g, 'gel', xout, 'Excise the target DNA band',
                           state=xout.state, condition='2% agarose gel')
    dissolution = g.input('dissolve_gel_stock', 'Buffer QG and isopropanol', K.CONDITION)
    dissolved = g.product('dissolved_gel', 'Dissolved gel slice and selected DNA before column capture',
                          K.MOLECULAR, state=xout.state)
    g.react('dissolve_gel', 'Dissolve the slice in Buffer QG at room temperature and add isopropanol',
            S.GENERIC, ((selected_gel, R.TEMPLATE), (dissolution, R.CONDITION)),
            (dissolved,), changes_molecule=False)
    column_bound = cleanup(g, 'minelute_bind', dissolved,
                           'Bind the DNA to the MinElute column and separate the load flowthrough',
                           state=xout.state)
    washed_column = cleanup(g, 'minelute_wash', column_bound,
                            'Wash the DNA-loaded column with Buffer QG and Buffer PE',
                            state=xout.state)
    x = cleanup(g, 'minelute_elute', washed_column, 'Recover the DNA eluate in Buffer EB',
                state=xout.state)
    retained = g.product('bioanalyzer_retained', 'Gel-selected library retained for sequencing',
                         K.MOLECULAR, state=x.state)
    sample = g.product('bioanalyzer_assay', 'Library aliquot for Bioanalyzer analysis', K.QC)
    g.react('bioanalyzer', 'Reserve a separate library aliquot for analysis', S.SPLIT,
            ((x, R.TEMPLATE),), (retained, sample), changes_molecule=False)
    analyzer = g.input('bioanalyzer_instrument', 'Bioanalyzer library assay', K.CONDITION)
    result = g.product('bioanalyzer_result', 'Analytical observation of the gel-selected library', K.QC)
    g.react('assess_library', 'Analyze the reserved aliquot on the Bioanalyzer', S.GENERIC,
            ((sample, R.TEMPLATE), (analyzer, R.CONDITION)), (result,), changes_molecule=False)
    g.mark_terminal(Terminal(result.id, Disposition.QC, 'Published analysis before HiSeq acquisition.'))
    x = retained
    lib = g.product('library', 'Gel-selected ChIP-nexus library', K.LIBRARY, state=x.state)
    run_source = 'He et al. published Supplementary Protocol 1, HiSeq single-end sequencing'
    instrument = g.input('hiseq', 'Illumina HiSeq', K.CONDITION, source=run_source)
    g.react('library_identity', 'Submit the retained library for single-end acquisition', S.GENERIC,
            ((x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id,), run_source)
    g.sequence(lib, SequencingPlan(
        library=x.state, primers=READ_PRIMERS, acquired_roles=("Read 1",), read_lengths=READ_LENGTHS,
        deposited_reads=K562_DEPOSITS,
        read_uses={"Read 1": "extract_then_include"},
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        limitation='Published Supplementary Protocol 1 specifies HiSeq single-end 50 cycles. '
                   'The two selected K562 TBP deposits contain fixed 51-base reads. '
                   'TruSeq Read 1 pairing is derived from the printed PCR primer. B01 is a '
                   'representative index component. Index acquisition is outside this view.',
    ))
    g.declare_reviewed_scope((
        'chromatin', 'initial_wash_condition', 'initial_wash',
        'end_repair_stock', 'end_repair', 'wash_repair_condition', 'wash_repair',
        'a_tail_stock', 'a_tail', 'wash_tail_condition', 'wash_tail',
        'adapter_u', 'adapter_b', 'anneal_adapter', 'ligase', 'adapter_ligate',
        'wash_ligate_condition', 'wash_ligate',
        'fill_stock', 'fill_nts', 'fill_buffer', 'fill', 'wash_fill_condition', 'wash_fill',
        'wash_lambda_condition', 'wash_lambda', 'wash_recj_condition', 'wash_recj',
        'elution_stock', 'elution', 'collect_supernatant_condition', 'collect_supernatant',
        'reverse_crosslink_stock', 'reverse_crosslink', 'rnase_stock', 'rnase',
        'pk_stock', 'pk', 'phenol_condition', 'phenol', 'ethanol_condition', 'ethanol',
        'allocate_qpcr', 'denature_stock', 'denature', 'circle_stock', 'circle_conditions',
        'circle', 'cut_oligo', 'anneal_cut', 'bamhi_stock', 'bamhi',
        'postcut_ethanol_condition', 'postcut_ethanol', 'postcut_wash_condition',
        'postcut_wash', 'postcut_resuspend_stock', 'postcut_resuspend', 'forward', 'reverse', 'phusion',
        'pcr_initiation', 'pcr', 'gel_condition', 'gel', 'dissolve_gel_stock', 'dissolve_gel',
        'minelute_bind_condition', 'minelute_bind', 'minelute_wash_condition', 'minelute_wash',
        'minelute_elute_condition', 'minelute_elute', 'bioanalyzer', 'bioanalyzer_instrument', 'assess_library', 'library_identity', 'library',
    ), SOURCE)
    return g.require_publishable()


def render_page():
    graph = protocol_graph()
    geometry = graph.steps['pcr'].geometry
    plan = graph.sequencing["library"]
    first_extension, _, _ = library_pcr_geometry(graph.materials['postcut_resuspend_product'].state)
    return '\n'.join((
        head(TITLE), '<main class="wrap" data-protocol-complete="true">', '<h1>ChIP-nexus</h1>',
        '<p><a href="https://doi.org/10.1038/nbt.3121">He et al. (2015)</a>, '
        'published detailed protocol, December 2014, Parts C–E.</p>',
        '<p class="research-notes"><a href="01_chemistry.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The published protocol specifies one 50-cycle HiSeq read. Read 1 '
        'starts with a five-base UMI and the fixed <code>CTGA</code> sequence '
        'used to filter reads. On the representative molecule, genomic sequence '
        'begins at cycle 10. After trimming the nine-base prefix, the oriented '
        'alignment start estimates the lambda exonuclease stop. The analysis '
        'uses the UMI with the mapped start and strand to flag duplicates. The two '
        'K562 TBP deposits store fixed 51-base reads.</p>',
        sp.diagram(plan.library, plan.primers,
                   caption="INFERRED — Read 1 direction on the representative B01 library. "
                           "B01 is a published index example with no sample assignment."),
        caveat('The retained genomic-side dA and first-copy register are inferred from the '
               'printed oligos. Actual genomic ends and physical index acquisition remain open.'),
        '<h2>From the on-bead genomic duplex to the gel-selected library</h2>',
        '<p>The Nexus adapter joins a dA-tailed end and its 5′ extension is copied. '
        'After end trimming, lambda exonuclease resects DNA to the protected '
        'boundary in the representative molecule. RecJf treats accessible '
        'single-stranded DNA before recovery. The retained strand circularizes '
        'and the cut oligo supplies a complementary BamHI strand for reopening. '
        'PCR copies the boundary into the library whose target band is '
        'recovered from the gel.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("a_tail_product", "wash_repair_kept"),
            ("ligated", "wash_tail_kept"),
            ("fill_product", "wash_ligate_kept"),
            ("lambda_product", "wash_trim_kept"),
            ("circle_product", "circle_input"),
            ("bamhi_product", "circle_product"),
            ("gel_kept", "postcut_resuspend_product"),
        )),
        '<details><summary>Read content and original K562 TBP run metadata</summary>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles),
        deposited_read_layouts(plan),
        '</details>',
        '<details><summary>PCR contacts after BamHI reopening and computed Read 1 landing</summary>',
        '<h2>Primer binding after BamHI reopening</h2>',
        panel(first_extension.rows(), caption='INFERRED — B01 primer on the reopened strand'),
        panel(geometry.rows(), caption='INFERRED — representative first-copy-derived duplex'),
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False),
        '</details>',
        '<details><summary>Cited ChIP-exo method</summary>',
        '<p>The cited 2012 ChIP-exo method establishes on-bead end processing and '
        'exonuclease trimming. ChIP-nexus follows its own Part C Dynabead workups and '
        'Illumina adapter-ligation route. The predecessor’s SOLiD adapter and '
        'downstream finishing do not supply this library.</p>',
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();g=protocol_graph();c('sourcebarcodepairedcorebuildsvalidduplex',len(adapter_duplex().strands),2)
    c('selectedUMIreadorientationreversecomplementsactualadapter',read_prefix_for_selected_umi('AACGT'),'ACGTTCTGA')
    c('onlyfivevariablebasesareninebaseprefixUMI',len(read_prefix_for_selected_umi('AACGT'))-len('CTGA'),5)
    p=PSPrimer(il.NEBNEXT_UNIVERSAL_PRIMER,len(il.NEBNEXT_UNIVERSAL_PRIMER)-2);c('terminalPSretainsTandextendability',(p.written[-3:],p.extendable_3oh),('C*T',True))
    try:PSPrimer('ACGT',1);bad=False
    except ValueError:bad=True
    c('wrongPSbondplacementrejected',bad,True)
    c('Fill-in wash preserves the inferred filled strand',
      g.materials['wash_fill_kept'].state is g.materials['fill_product'].state, True)
    c('sourceqPCRdoesnotfeedcircle',g.steps['denature'].inputs[0].material,'library_11ul')
    c('PCR geometry uses the copy made from the reopened strand in the same tube',
      g.steps['pcr'].geometry.template is g.materials['pcr_first_copy'].chemical_state, True)
    c('cutdebrisreachessourceethanolcleanup',g.steps['postcut_ethanol'].inputs[0].material,'bamhi_product')
    c('noRNA-templateassumptionfromiCLIPancestry','reverse_transcription' not in g.steps,True)
    c('Selected publication scope passes the graph gate',g.publication_problems(),[])
    spans = sp.feature_spans(g.materials['library'].state, READ_PRIMERS, READ_LENGTHS)
    c('Published Read 1 starts with the five-base UMI',
      [(span.cycle_start, span.cycle_end) for span in spans if span.feature == UMI], [(1, 5)])
    c.report()
if __name__=='__main__':selftest()
