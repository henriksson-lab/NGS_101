"""icSHAPE2016 native markedRNA, interruptedssDNA primer and circularPCR input."""
from dataclasses import replace

from chemdraw import Construct, Scene, Segment, MolecularState, complement_segments, feature, circle_rows, iupac_complement, revcomp
from protocol_model import role
from protocol_graph import (AnnotationSlot, Disposition, InputRole as I, MaterialKind as M,
                            DetailView, ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy,
                            StepKind as K, Terminal)
from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry
from illumina import TRUSEQ_READ1
from pcr import PCRGeometry, PrimerExtension
import seqprimers as sp
TITLE='icSHAPE — source-native clickSHAPE library'
NOTES='01_icshape.html'
VOR = "https://www.encodeproject.org/documents/8d2af6e5-2104-44c8-abd3-9ffc1894b621/%40%40download/attachment/nprot.2016.011.pdf"
SOURCE = f'<a href="{VOR}">Flynn et al., Nature Protocols (2016)</a>, Reagent Setup and Steps 39–72.'
CAVEAT = ("The NAI-N3 branch uses the ddC-blocked adapter. The published primer order "
          "shows AACC as an example. This diagram models the reported in-vivo sample ACCT "
          "in sequencing orientation, with inferred AGGT in the corresponding RT primer. "
          "The two non-nucleotide C18 links remain in the circle.")
ADAPTER='AGATCGGAAGAGCGGTTCAG'
RTHANDLE='AGATCGGAAGAGCGTCGTGGA'
RTTAIL='TACTGAACCGC'
RT_ORDER='/5phos/DDDNNAACCNNNN'+RTHANDLE+'/iSp18/GGATCC/iSp18/'+RTTAIL
P5='AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'
P3='CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT'
SAMPLE_READ = "ACCT"
SAMPLE = feature('icshape.sample','sample_index','fixed',
                 note='Reported ACCT in-vivo sample barcode, shown as AGGT in the inferred RT primer.')
UMI5=feature('icshape.umi5','umi','degenerate',group='icshape.umi',part='1',note='Five original RT-primer positions DDDNN; the read shows the complementary NNHHH.')
UMI4=feature('icshape.umi4','umi','random',group='icshape.umi',part='2',note='Four original RT-primer positions NNNN, read before the sample barcode.')
SEQ_PRIMERS = (
    sp.custom("Read 1", "Standard Illumina Read 1 footprint", TRUSEQ_READ1,
              "Source Steps 68–72 and the complete printed P5-Solexa primer"),
)
COPY_SCOPE = ("Inferred linear candidate: P5 copies the barcode and captured RNA interval across "
              "the closure and stops before the second C18 linker. P3 pairs to the copied adapter side.")
FINAL_CAPTION = "Inferred P5/P3 library for the in-vivo ACCT example"
SEQUENCING_ENDING = ("Step 68 recommends 75-base single-end acquisition and omits the standard "
                     "index read because the sample barcode is inline. The published analysis "
                     "trims the 13-base prefix and shifts the mapped RT-stop coordinate to call the adduct.")
RT_FOOTPRINT = next(width for width in range(len(RTTAIL), 0, -1) if ADAPTER.endswith(revcomp(RTTAIL[-width:])))
COPIED_ADAPTER = revcomp(ADAPTER[:-RT_FOOTPRINT])
INSERT = Segment("RNA-derived RT-stop interval", "XXXX", placeholder=True, inferred=True,
                 note="Schematic width; insert length and sequence vary.")


def rt_parts():
    return [
        Segment("Original UMI5", "DDDNN", placeholder=True, feature=UMI5),
        Segment("RT-primer sample barcode", revcomp(SAMPLE_READ), feature=SAMPLE, inferred=True),
        Segment("Original UMI4", "NNNN", placeholder=True, feature=UMI4),
        Segment("RT handle", RTHANDLE),
        role("first iSp18 non-nucleotide spacer"),
        Segment("Inter-linker GGATCC", "GGATCC"),
        role("second iSp18 non-nucleotide spacer"),
        Segment("Annealing RT tail", RTTAIL),
    ]

def rt_primer():
 sc=Scene();sc.strand('RTprimer',rt_parts(),mod5='p',label='actual interruptedDNA primer; two internalchemical spacers');return sc

def adapter_state():
 sc=Scene();sc.strand('adapter',[Segment('sourceadapterDNA',ADAPTER),Segment('physicalterminalddC','C',note='source/3ddC/ addsphysicaldeoxyC; no3′OH')],mod5='App',mod3='ddC-blocked',label='NAI-N3branchadapter');sc.ligation_end('adapter','sourceadapterDNA',kind='single-strand',polarity='5-prime',owner='adapter',text='activated5′App acceptsRNA3′OH');return sc


def rt_contact():
    sc = Scene()
    sc.strand("ligated RNA", (
        role("RNA fragment"),
        Segment("Adapter copy interval", ADAPTER[:-RT_FOOTPRINT]),
        Segment("Adapter RT contact", ADAPTER[-RT_FOOTPRINT:]),
        Segment("Blocked ddC", "C"),
    ), label="Selected ligated RNA and DNA adapter")
    sc.anneal("RT primer tail", (
        Segment("Unpaired RT tail prefix", RTTAIL[:-RT_FOOTPRINT], inferred=True),
        Segment("Matched RT tail suffix", RTTAIL[-RT_FOOTPRINT:], inferred=True),
    ), to="ligated RNA", pair=("Matched RT tail suffix", "Adapter RT contact"),
        unpaired=("Unpaired RT tail prefix",), label="Inferred contact of the written RT primer suffix")
    return sc

def p5_circle_footprint():
    """Draw a compatible P5 site without assigning the order of the first cycle."""
    prefix = rt_parts()[:3]
    target = Segment("RT handle footprint", RTHANDLE[:19], inferred=True)
    primer_tail = Segment("P5 5′ tail", P5[:-19])
    primer_arm = Segment("P5 3′ arm", P5[-19:])
    insert = role("RT-stop-derived copy")
    scene = Scene()
    scene.strand("circle arc", [insert, *prefix, target,
                                Segment("RT handle remainder", RTHANDLE[19:])],
                 label="Local arc of the interrupted cDNA circle")
    scene.anneal("P5", [primer_tail, primer_arm], to="circle arc",
                 pair=(primer_arm.name, target.name), unpaired=(primer_tail.name,))
    scene.junction("circle arc", insert.name, prefix[0].name, "CircLigase closure")
    return scene


def inferred_pcr(p5, p3):
    """Continue the P5 copy on a source-defined nucleotide arc ending at a C18 linker."""
    handle_footprint = p5.top()[-19:]
    if revcomp(handle_footprint) != RTHANDLE[:19]:
        raise ValueError("The chosen P5 footprint must match the circular RT handle")
    prefix = [replace(part, bottom=iupac_complement(part.top)) if part.placeholder else part
              for part in rt_parts()[:3]]
    copied_prefix = tuple(
        replace(copied, bottom=source.top[::-1]) if source.bottom is not None else copied
        for source, copied in zip(reversed(prefix), complement_segments(prefix), strict=True)
    )
    first = Construct((
        *p5,
        *copied_prefix,
        INSERT,
        Segment("Copied adapter arm", revcomp(COPIED_ADAPTER), inferred=True),
        Segment("Copied RT tail", revcomp(RTTAIL), inferred=True),
    ), name="Inferred founding P5 extension")
    adapter_copy = revcomp(COPIED_ADAPTER + RTTAIL)
    footprint = next(n for n in range(len(p3), 0, -1) if revcomp(p3.top()[-n:]) in adapter_copy)
    p3_extension = PrimerExtension(first, p3, footprint, COPY_SCOPE)
    opposing = p3_extension.product()
    sense = PrimerExtension(opposing, p5, len(p5), COPY_SCOPE).product()
    if Construct(complement_segments(list(sense))).top().upper() != opposing.top().upper():
        raise ValueError("The corresponding linear PCR products must complement each other")
    labels = ("P5-Solexa", "UMI4", "Sample barcode ACCT", "UMI5 complement",
              INSERT.name, "P3-Solexa complement")
    final = Construct(tuple(replace(part, name=label)
                            for part, label in zip(sense, labels, strict=True)),
                      name="Inferred icSHAPE ACCT library")
    return p3_extension, final


def native_state(stage):
 sc=Scene()
 if stage in ('raw','modified','clicked','fragmented','repaired','ligated'):
  r=role('original cellularRNA; physicalU; '+('NAI-N3 2′Oadducts remain nucleotide substituents' if stage!='raw' else 'nativefold/modifications unassigned'))
  parts=[r]
  if stage=='ligated':parts += [Segment('ligatedadapter',ADAPTER),Segment('terminalddC','C',note='originaladapter ddC physicalC;3′blocked')]
  sc.strand('RNA',parts,mod3='ddC' if stage=='ligated' else 'OH' if stage=='repaired' else '',label='originalRNA '+stage+'; biotin-clickedadducts' if stage in ('clicked','fragmented','repaired','ligated') else 'originalRNA '+stage)
  if stage == 'repaired':
   sc.ligation_end('RNA', r.name, kind='single-strand', polarity='3-prime', owner='substrate')
  sc.strand('otherRNA',[role('independent unmodified/unclickedRNA and possible otherinputpolymers; enrichment not pureclass')])
 elif stage in ('rt','released'):
  sc.strand('cDNA',[*rt_parts(), Segment('Copied adapter arm', COPIED_ADAPTER, inferred=True), role('DNA copy of RNA ending at RT stop')],mod5='p',label='actual native interruptedssDNA; sourceRNAadduct/biotin not copied')
  sc.strand('RNAlineage',[role('originalbiotinylatedRNA plus unmodifiedRNA' if stage=='rt' else 'possibleRNasehydrolysates/retainedRNA fragments; chemicaldigestion not physicalclearance')])
 elif stage=='circle':
  parts=[*rt_parts(), Segment('Copied adapter arm', COPIED_ADAPTER, inferred=True), role('RT-stop DNA copy')]
  rows=list(circle_rows(Construct(parts,name='native interruptedssDNAcircle'),closure_label='sourceCircLigase linksDNA3′OH toprimer5′P; originaliSp18spacers remain internal'))
  sc.strand('residual',[role('possible unreactedlinearssDNA, RNAhydrolysates, nativeoligos; no separationatclosure')]);rows.extend(sc.rows());return MolecularState('actual interruptedssDNAcircle plusresidualclasses',tuple(rows))
 sc.strand('residuals',[role('possible co-carried originalpolymers/oligofragments; classspecificrecovery unresolved')])
 return sc

def oligos():return [f'NAI-N3branch3′adapter—5′-/5rApp/{ADAPTER}/3ddC/-3′',f'RTprimer1—5′-{RT_ORDER}-3′',f'P5-Solexa—5′-{P5}-3′',f'P3-Solexa—5′-{P3}-3′']

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(i,l,k=M.CONDITION,state=None):return g.input(i,l,k,state=state)
 def prod(i,l,stage,kind=M.MOLECULAR):return g.product(i,l,kind,state=native_state(stage))
 def op(i,l,k,x,extra,state):
  y=g.product(i+'_out',l,M.MOLECULAR,state=state);g.react(i,l,k,((x,I.TEMPLATE),*extra),(y,));return y
 def clean(i,l,x):
  s=inp(i+'_selection',l,M.SELECTION);y=g.product(i+'_out',l+'retainedmixture',x.kind,state=x.state);w=g.product(i+'_waste','physically nonretainedfraction',M.WASTE)
  g.react(i,l,K.CLEANUP,((x,I.TEMPLATE),(s,I.SELECTION)),(y,w));g.discard(w,'Actualsourcephysical fraction; classpurity/recovery not presumed.');return y
 raw=g.input('cellular_rna','RNA in independentlytreated cellaliquot; selectedNAI-N3branch',M.BIOLOGICAL,state=native_state('raw'),primary=True)
 nai=inp('nai_n3','100mMNAI-N3;37°C5min');x=op('acylate','Acylate flexibleRNA2′OH',K.CHEMICAL_CONVERSION,raw,((nai,I.CONDITION),),native_state('modified'))
 harvest=inp('harvest_selection','Centrifuge and remove reaction supernatant',M.SELECTION)
 cells=prod('harvested_cells','Harvested cells carrying modified RNA','modified')
 medium=g.product('harvest_supernatant','Removed reaction supernatant',M.WASTE)
 g.react('harvest_cells','Stop modification by harvesting cells',K.CLEANUP,
         ((x,I.TEMPLATE),(harvest,I.SELECTION)),(cells,medium),changes_molecule=False)
 g.discard(medium,'The source removes the reaction supernatant.')
 phase_reagents=inp('rna_phase_reagents','TRIzol LS and chloroform after cell harvest and PBS resuspension')
 aqueous=prod('aqueous_rna','RNA-containing aqueous phase','modified')
 phase_waste=g.product('rna_nonaqueous','Nonaqueous extraction material',M.WASTE)
 g.react('extract_aqueous_rna','Extract and transfer the RNA-containing aqueous phase',K.EXTRACTION,
         ((cells,I.TEMPLATE),(phase_reagents,I.CONDITION)),(aqueous,phase_waste),
         changes_molecule=False)
 g.discard(phase_waste,'Outside the transferred aqueous phase.')
 x=clean('isolate_rna','Add ethanol, purify on RNeasy midi and elute with water',aqueous)
 for n in (1,2):x=clean('polya'+str(n),'PolyAPuristMAG round'+str(n)+'; sourcepolyAselection/wash',x)
 x=clean('polya_rneasy','Lyophilize/RNeasymini RNAcleanup',x)
 click=inp('dibo_biotin','DIBO-biotin',M.MOLECULAR);cond=inp('click_condition','Copper-free click, 1.85 mM DIBO-biotin, 37 °C, 2 h (Step 19)')
 x=op('click','Clickbiotin onRNA NAI-N3azides',K.CHEMICAL_CONVERSION,x,((click,I.STRUCTURAL),(cond,I.CONDITION)),native_state('clicked'));x=clean('click_cleanup','ZymoRNA C&C5;freeze-dry',x)
 frag=inp('fragmentation_condition','95°Cpreheat60s;fragmentationreagent30–60s');x=op('fragment','FragmentoriginalclickedRNA',K.FRAGMENTATION,x,((frag,I.CONDITION),),native_state('fragmented'))
 stop=inp('fragment_stop','sourcefragmentationstopsolution;ice');x=op('stop_fragment','Stop fragmentation',K.QUENCHING,x,((stop,I.CONDITION),),x.state);x=clean('fragment_cleanup','ZymoRNA C&C5;freeze-dry',x)
 repair=inp('end_repair','FastAP and T4 PNK',M.CATALYST);repair_cond=inp('end_repair_condition','37 °C, 1 h');x=op('repair','RepairRNA3′ends',K.END_REPAIR,x,((repair,I.CATALYST),(repair_cond,I.CONDITION)),native_state('repaired'))
 ad=inp('adapter','sourceNAI-N3adapterApp plusphysical3′ddC',M.ADAPTER,adapter_state());lig=inp('t4_rnl1','T4 RNA ligase 1, high concentration',M.CATALYST);lig_cond=inp('ligation_condition','25 °C, 3 h')
 acceptor=x.state.strands['RNA'].segs
 donor=ad.state.strands['adapter']
 ligated_view=Scene()
 ligated_view.strand('adapter-ligated RNA', [*acceptor, *donor.segs], mod3=donor.mod3,
                      label='Selected local ligation product')
 ligated_view.junction('adapter-ligated RNA', acceptor[-1].name, donor.segs[0].name,
                        'RNA 3′ hydroxyl to adapter 5′ end')
 ligated_view.strand('other RNA', x.state.strands['otherRNA'].segs)
 ligated_view.strand('reaction companions',
                      [role('Unligated strands, free adapter and other possible reaction material')])
 ligated=g.product('ligated','RNA3′adapterligated originalRNA',M.MOLECULAR,state=ligated_view)
 g.react('ligate','Ligate RNA3′OH toadapter5′App',K.LIGATION,((x,I.TEMPLATE),(ad,I.STRUCTURAL),(lig,I.CATALYST),(lig_cond,I.CONDITION)),(ligated,),geometry=AdapterLigationGeometry.known('single-strand',x.state,ad.state,statement='Procedure26 explicitlyT4RNA ligase1; activatedadapter5′App andphysical3′ddC blocking.'))
 x=clean('ligation_cleanup','ZymoRNA C&C5;freeze-dry',ligated);x=clean('rna_page','DenaturingPAGE isolateadapterligatedRNA >~40nt; SpinX/Amiconelution',x);x=clean('rna_page_column','ZymoRNA C&C5;freeze-dry',x)
 rp=inp('rt_primer','RT-primer family with inferred AGGT for in-vivo sample ACCT',M.OLIGO,rt_primer());rt=inp('ssiii','SuperScript III',M.CATALYST);rt_cond=inp('rt_condition','25 °C 3 min, 42 °C 5 min, 52 °C 30 min')
 x=op('rt','Reverse-transcribe RNA beforestreptavidinenrichment',K.REVERSE_TRANSCRIPTION,x,((rp,I.STRUCTURAL),(rt,I.CATALYST),(rt_cond,I.CONDITION)),native_state('rt'))
 g.annotate(DetailView("rt", "Source-oligo contact at the adapter",
                        "The longest exact 3′ RT-primer suffix pairs with the ligated adapter. "
                        "A complete binding population is not assigned.", state=rt_contact()))
 beads=inp('streptavidin','Dynabeads MyOne C1 streptavidin beads',M.SELECTION);capture_cond=inp('capture_condition','25 °C, 45 min');bound=prod('bound','beadboundbiotinRNA/cDNA hybrids pluspossibleofftargets','rt');unbound=g.product('unbound','removedcapturesupernatant',M.WASTE)
 g.react('capture','CapturebiotinylatedRNA/cDNA hybrids',K.AFFINITY_CAPTURE,((x,I.TEMPLATE),(beads,I.SELECTION),(capture_cond,I.CONDITION)),(bound,unbound));g.discard(unbound,'Physicalunboundfraction; not a guaranteeofcompleteunmodifiedRNA exclusion.')
 x=clean('capture_washes','Five4MSHAPEwashes then twoPBSwashes',bound)
 rnase=inp('rnase_release','RNase A/T1 and RNase H with D-biotin',M.CATALYST);rnase_cond=inp('rnase_release_condition','37 °C, 30 min');p3_elution=inp('p3_elution_primer','P3-Solexa primer aliquot in the elution mix',M.OLIGO,Construct([Segment('P3',P3)]))
 x=op('digest_rna','DigestoriginalRNA oncapturedbeads; not physicaldisposal',K.DIGESTION,x,((rnase,I.CATALYST),(p3_elution,I.STRUCTURAL),(rnase_cond,I.CONDITION)),native_state('released'))
 heat=inp('dmso_heat','DMSO95°C4min; magneticbeadseparation',M.CONDITION)
 released=prod('released','elutedactualssDNA pluspossibleRNAhydrolysates','released');beadw=g.product('bead_waste','magnetically separatedbeads',M.WASTE)
 g.react('elute','DMSO/heat release and magnetictransferofsupernatant',K.STRAND_SEPARATION,((x,I.TEMPLATE),(heat,I.CONDITION)),(released,beadw));g.discard(beadw,'Sourcebeadseparation; cDNA-containing supernatant retained.')
 x=clean('cdna_column','ZymoDNA C&C5 nonstandard7×buffer+ethanol;recoverSS≥20nt',released);x=clean('cdna_page','6%denaturingPAGE isolatecDNA>70nt;SpinX/Amicon',x);x=clean('cdna_page_column','ZymoDNA C&C5 sourceSSconditions',x)
 cl=inp('circligase','CircLigase II with Mn2+',M.CATALYST);cl_cond=inp('circligase_condition','60 °C, 2 h');circle=prod('circle','actual sourceinterruptedssDNA circle','circle')
 g.react('circle_closure','Circularize native5′P/3′OH cDNA',K.CIRCULARIZATION,((x,I.TEMPLATE),(cl,I.CATALYST),(cl_cond,I.CONDITION)),(circle,),geometry=CircularizationGeometry.known('single-strand intramolecular ligation',statement='Sourceprimer5′P andactualRTcDNA3′OH; internalchemicalspacers remainonoriginalcircle.'))
 x=clean('circle_cleanup','ZymoDNA C&C5 sourceSSconditions',circle)
 pcr_source = "Flynn et al. published protocol, Steps 49 and 58–61"
 primer_stock = g.input('pcr_solexa_primer_mix', 'Fresh forward and reverse Solexa PCR primer mix',
                        M.MOLECULAR, source=pcr_source)
 p5 = g.product('p5_primer', 'P5-Solexa component of the PCR mix', M.OLIGO,
                state=Construct([Segment('P5', P5)]))
 p3 = g.product('p3_primer', 'P3-Solexa component of the PCR mix', M.OLIGO,
                state=Construct([Segment('P3', P3)]))
 g.react('pcr_solexa_primer_components', 'Identify the two primer components in the PCR mix',
         K.GENERIC, ((primer_stock,I.TEMPLATE),), (p5,p3), changes_molecule=False,
         source=pcr_source)
 g.declare_reviewed_scope(('p3_elution_primer', 'pcr_solexa_primer_mix',
                           'pcr_solexa_primer_components'), pcr_source)
 pol = inp('phusion', 'Phusion HF PCR master mix', M.CATALYST)
 dye = inp('production_sybr', 'SYBR Green I in the productive amplification', M.CONDITION)
 p3_contact, final = inferred_pcr(p5.state, p3.state)
 lib = g.product('pcr_library', 'Linear PCR product under the C18-stop model',
                 M.LIBRARY, state=final, inferred=True)
 g.react('library_pcr', 'Amplify the recovered circular cDNA with P5 and P3',
         K.PCR, ((x,I.TEMPLATE),(p5,I.STRUCTURAL),(p3,I.STRUCTURAL),(pol,I.CATALYST),
                 (dye,I.CONDITION)), (lib,), source=pcr_source,
         geometry=PCRGeometry.unavailable(x.state, reason=COPY_SCOPE))
 g.annotate(DetailView('library_pcr', 'Candidate P5 contact on the closed cDNA',
                        'P5 has a 19-base 3′ contact in the RT handle. Both C18 links remain in the circle.',
                        state=p5_circle_footprint()))
 g.annotate(DetailView('library_pcr', 'Candidate P3 contact on the founding P5 copy',
                        'The P3 3′ end spans the adapter-arm and RT-tail copy in the inferred path.',
                        p3_contact))
 x=clean('pcr_column','ZymoDNA C&C5 sourcePCRconditions5×buffer;freeze-dry',lib);x=clean('library_page','6%nativePAGE cutabove~150bp;exclude120–130bpdimers;SpinX/Amicon',x);x=clean('final_column','ZymoDNA C&C5;~24µlfinal',x)
 sample=g.product('final_qc_sample','1 µL of the cleaned library',M.QC,state=x.state)
 stock=g.product('retained_library_stock','Cleaned library retained for sequencing',M.LIBRARY,state=x.state)
 g.react('allocate_final_qc','Withdraw a separate aliquot for library quantification',K.SPLIT,
         ((x,I.TEMPLATE),),(sample,stock),changes_molecule=False)
 assay=inp('final_bioanalyzer','High-sensitivity Bioanalyzer chip')
 measurement=g.product('final_library_quantity','Analytical library quantity',M.QC)
 g.react('measure_final_library','Quantify the reserved library aliquot',K.GENERIC,
         ((sample,I.TEMPLATE),(assay,I.CONDITION)),(measurement,),changes_molecule=False)
 g.mark_terminal(Terminal(measurement.id,Disposition.QC,'Step 68 library quantification.'))
 g.sequence(stock, SequencingPlan(library=final, primers=SEQ_PRIMERS, acquired_roles=('Read 1',),
                                  read_lengths={'Read 1':75}, read_uses={'Read 1':'extract_then_include'},
                                  read_length_basis='recommended', limitation=SEQUENCING_ENDING))
 g.annotate(SourceDiscrepancy(
     "p3_elution_primer", "Printed P3 concentration in Step 49",
     (SourceClaim("Step 49 recipe", "1 µL of 1 µM P3 in 50 µL total"),
      SourceClaim("Step 49 concentration column", "20 mM final P3")),
     "The graph uses the printed stock and aliquot.",
     "The listed stock and volumes imply 20 nM after mixing.",
     "The protocol does not state which of the two values was intended.", slot=AnnotationSlot.INTRO))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('end_repair_condition','ligation_condition','rt_condition','capture_condition','rnase_release_condition','circligase_condition','cellular_rna','nai_n3','acylate','harvest_selection','harvest_cells','rna_phase_reagents','extract_aqueous_rna','isolate_rna_selection','isolate_rna','polya1_selection','polya1','polya2_selection','polya2','polya_rneasy_selection','polya_rneasy','dibo_biotin','click_condition','click','click_cleanup_selection','click_cleanup','fragmentation_condition','fragment','fragment_stop','stop_fragment','fragment_cleanup_selection','fragment_cleanup','end_repair','repair','adapter','t4_rnl1','ligate','ligation_cleanup_selection','ligation_cleanup','rna_page_selection','rna_page','rna_page_column_selection','rna_page_column','rt_primer','ssiii','rt','streptavidin','capture','capture_washes_selection','capture_washes','rnase_release','p3_primer','digest_rna','dmso_heat','elute','cdna_column_selection','cdna_column','cdna_page_selection','cdna_page','cdna_page_column_selection','cdna_page_column','circligase','circle_closure','circle_cleanup_selection','circle_cleanup','p5_primer','phusion','production_sybr','library_pcr','pcr_column_selection','pcr_column','library_page_selection','library_page','final_column_selection','final_column','final_column_out','allocate_final_qc','final_bioanalyzer','measure_final_library','retained_library_stock')
