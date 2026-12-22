"""Chem-seq with an inferred legacy Solexa genomic DNA library."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem,SourceCoverage
from chemdraw import Construct, Scene, Segment, oligo, revcomp
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from illumina import TRUSEQ_P5_FULL, TRUSEQ_READ1
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
import seqprimers as sp
AUTHORITY = ("Anders et al. 2014, published Online Methods (user browser download 2026-12-20) for the "
             "selected bio-JQ1 routes, and published Supplementary Methods p. 3 for the affinity probe. "
             "The associated manuscript PMC4189815 carries the same capture text.")
LIBRARY_SOURCE = ("Marson et al. 2008 Supplemental Data p. 7, ChIP-seq Sample Preparation; "
                  "Illumina Adapter Sequences 1000000002694, Legacy Genomic DNA")
MARSON_SUPPLEMENT = "https://ars.els-cdn.com/content/image/1-s2.0-S0092867408009380-mmc1.pdf"
OLIGO_URL = "https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm"
SOLEXA_PCR2 = "CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT"
SOLEXA_PHOSPHORYLATED = "GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG"
DEPOSIT = DepositedReadLayout("SRR675382", (("Read 1", 40),),
                             "https://www.ncbi.nlm.nih.gov/sra/SRR675382")


def inferred_oligo(name, bases, tag=None):
    return Construct([Segment(name, bases, tag, inferred=True)], name=name)


def legacy_adapter():
    unmodified = TRUSEQ_READ1
    phosphorylated = SOLEXA_PHOSPHORYLATED
    stem = unmodified[:-1][-12:]
    if revcomp(stem) != phosphorylated[:len(stem)] or not unmodified.endswith("T"):
        raise ValueError("The Solexa adapter orders must form a 12-base stem with a 3′ dT.")
    long = (
        Segment("Read 1 fork arm", unmodified[:-len(stem) - 1], "r1", inferred=True),
        Segment("Read 1 stem", stem, "r1", inferred=True),
        Segment("Adapter 3′ dT", unmodified[-1:], "r1", inferred=True),
    )
    short = (
        Segment("Phosphorylated adapter stem", phosphorylated[:len(stem)], inferred=True),
        Segment("Opposite fork arm", phosphorylated[len(stem):], inferred=True),
    )
    adapter = Scene()
    adapter.strand("long", long, label="Solexa adapter strand with 3′ dT")
    adapter.anneal("short", short, to="long", pair=(short[0].name, long[1].name),
                   label="5′-phosphorylated Solexa adapter strand", mod5="p",
                   unpaired=(short[1].name,))
    adapter.ligation_end("long", long[-1].name, kind="cohesive", polarity="3-prime",
                         owner="adapter", text="3′ dT")
    return adapter


def ligated_reference(tailed, adapter):
    genomic, tail = tailed.strands["top"].segs
    left = adapter.strands["long"].segs
    right = adapter.strands["short"].segs
    strand = (*left, genomic, tail, *right)
    scene = Scene()
    scene.strand("top", strand, label="INFERRED — adapter-ligated genomic strand")
    scene.anneal("bottom", strand, to="top", pair=(genomic.name, genomic.name),
                 label="Opposite adapter-ligated strand",
                 unpaired=(left[0].name, right[-1].name))
    for name in ("top", "bottom"):
        scene.junction(name, left[-1].name, genomic.name, "Sealed adapter–insert junction")
        scene.junction(name, tail.name, right[0].name, "Sealed insert–adapter junction")
    return scene


PROBE={'source_name':'bio-JQ1(S)','ligand_class':'active-enantiomerBETbromodomainligand','capture_handle':'biotin','probe_covalent_linkage':'sourcePEG-linkedamideclass','probe_target_binding':'sourceaffinity/noncovalentclass','not_an_identifier':'NoDNAbarcode, UMI orgenomicsequenceencodedbybiotin','full_atommap':'unassembled'}
IN_VIVO={'cells_per_sample':200000000,'probe_uM':5,'formaldehyde_percent':1,'minutes':20,'simultaneous':True}
IN_VITRO={'formaldehyde_percent':1,'fix_minutes':20,'probe_on_beads_uM':200,'bead_loading_hours':6,'bead_loading_washes':4}
RECOVERY={'elution_SDS_percent':10,'elution_C':65,'elution_minutes':15,'crosslink_reversal':'overnight65C'}

class Trace:
    def __init__(self,g,x):self.g=g;self.x=x
    def inp(self,key,label,kind=K.CONDITION,role=R.CONDITION,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.inp(key,label,K.CATALYST,R.CATALYST)
    def op(self,key,label,ports=(),*,kind,product=None,chemical_state=None):
        y=self.g.product(key+'_product',product or 'Preparation carried into the next step',K.MOLECULAR,**({'chemical_state':chemical_state}if chemical_state else{}))
        kw={'changes_molecule':False}if kind==S.GENERIC else{}
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(ports),(y,),**kw);self.x=y
    def cleanup(self,key,label,ports=()):
        y=self.g.product(key+'_kept','Retained fraction',K.MOLECULAR);w=self.g.product(key+'_excluded','Removed fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),)+tuple(ports)+(self.inp(key+'_conditions',label),),(y,w));self.g.discard(w,'Removed during cleanup');self.x=y
    def allocation(self,key,label):
        a=self.g.product(key+'_selected','Purified DNA taken into library preparation',K.MOLECULAR);r=self.g.product(key+'_remainder','Purified DNA left in the original stock',K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(a,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'The original stock has no reported downstream use.'));self.x=a


# Explicitly reviewed source inventory: fixed target groups, NOT derived from graph keys.
REVIEWED_COMMON = ('cells', 'bio_jq1', 'quench', 'tris_quench', 'quench_conditions', 'cell_pellet', 'cell_pellet_conditions', 'pellet_wash', 'pellet_wash_conditions', 'cell_lysis', 'cell_lysis_conditions', 'nuclei', 'nuclei_conditions', 'sonication', 'sonication_conditions', 'clarification', 'clarify_conditions', 't1_beads', 'bead_bsa', 'bead_preparation_conditions', 'prepare_beads', 'capture', 'elute', 'elution_conditions', 'reverse_crosslinks', 'reverse_conditions', 'rnase', 'rnase_enzyme', 'pk', 'proteinase_k', 'sequencing_allocation', 'ngs_finishing_inventory', 'ngs_finishing', 'library_forward', 'library_reverse', 'library_polymerase', 'library_pcr', 'library')
REVIEWED_IN_VIVO = ('drug_fix', 'fa', 'drug_fix_conditions')
REVIEWED_IN_VITRO = ('fix', 'fa', 'fix_conditions', 'bead_loading_wash', 'loading_wash_bsa', 'loading_wash_conditions')
def reviewed_inventory(g, route):
    g.declare_reviewed_scope(REVIEWED_COMMON, 'Anders et al. associated manuscript Methods, JQ1 capture and recovery. Published Supplementary Methods p. 3 identifies the probe. Marson et al. identifies the Solexa library family.')
    g.declare_reviewed_scope(REVIEWED_IN_VIVO if route=='in_vivo' else REVIEWED_IN_VITRO, 'Anders et al. associated manuscript Methods, in vivo and in vitro Chem-seq.')
    g.cover_source_item(SourceCoverage('source_version','modelled','library'))
    g.cover_source_item(SourceCoverage('molecular_relations','modelled','capture'))
    g.cover_source_item(SourceCoverage('finishing_scope','modelled','ngs_finishing'))

def protocol_graph():return preparation_graph('in_vivo')

def preparation_graph(route='in_vivo'):
    if route not in ('in_vivo','in_vitro'):raise ValueError('Select a sourceJQ1route, notAT7519/psoralenrecipeinheritance')
    g=ProtocolGraph('Chem-seq, MM1.S bio-JQ1, '+route,authority=AUTHORITY,representation='published_instance')
    cells=g.input('cells','Exponentially growing MM1.S cells, 200 million per in vivo sample',K.BIOLOGICAL,primary=True);b=Trace(g,cells)
    g.add_source_item(SourceItem('source_version','The final paper is titled Genome-wide localization of small molecules. The author manuscript is titled Genome-wide determination of drug localization.','The published Online Methods were read and give the same capture, wash, elution and recovery text as the author manuscript. Published Supplementary Methods p. 3 identifies the probe.'))
    g.add_source_item(SourceItem('molecular_relations','Biotin is covalently linked to JQ1. The probe binds BET proteins, formaldehyde fixes the associated chromatin, and streptavidin captures the biotin.','Probe occupancy and the exact crosslinks remain unassigned.'))
    g.add_source_item(SourceItem('finishing_scope','Published Methods reference 34 for DNA purification and 33 for sequencing; library construction is only cited, not described.','Reference 33 describes modified Solexa genomic DNA preparation and linker-mediated PCR. The modeled adapter, PCR and Read 1 geometry use the legacy Illumina orders as an inference.'))
    probe=g.input('bio_jq1','Prepared biotinylated JQ1(S)',K.MOLECULAR,chemical_state=PROBE.copy())
    if route=='in_vivo':
        b.op('drug_fix','Add 5 µM bio-JQ1 and 1% formaldehyde together for 20 min',ports=((probe,R.STRUCTURAL),b.inp('fa','1% formaldehyde',K.MOLECULAR,R.STRUCTURAL),b.inp('drug_fix_conditions','20 min in culture medium')),kind=S.CROSS_LINKING,product='Fixed cells containing ligand-associated chromatin',chemical_state={'probe':PROBE.copy(),'protein_DNA':'Sourceformaldehyde-crosslinkedclasses','drug_target':'Noncovalentaffinityclass, notdrugDNAbond'})
    else:b.op('fix','Fix untreated cells with 1% formaldehyde for 20 min',ports=(b.inp('fa','1% formaldehyde',K.MOLECULAR,R.STRUCTURAL),b.inp('fix_conditions','20 min in culture medium')),kind=S.CROSS_LINKING,product='Fixed cells before probe capture')
    b.op('quench','Quench fixation with 300 mM Tris, pH 7.5',ports=(b.inp('tris_quench','Tris quench reagent',K.MOLECULAR,R.STRUCTURAL),b.inp('quench_conditions','300 mM Tris, pH 7.5, final concentration')),kind=S.QUENCHING)
    b.cleanup('cell_pellet', 'Harvest cells and retain the pellet after centrifugation')
    b.cleanup('pellet_wash', 'Wash the retained cell pellet three times with PBS')
    b.op('cell_lysis','Lyse the cells and release nuclei',ports=(b.inp('cell_lysis_conditions','HEPES, NaCl, EDTA, glycerol, NP-40, Triton X-100 and protease inhibitors'),),kind=S.EXTRACTION)
    b.cleanup('nuclei','Retain the nuclei and wash once in Tris buffer with 200 mM NaCl')
    b.op('sonication','Sonicate the nuclei on ice at 18 W for ten 30 s pulses with 30 s intervals',ports=(b.inp('sonication_conditions','HEPES buffer with NaCl, EDTA, EGTA, Triton X-100, deoxycholate, SDS and protease inhibitors'),),kind=S.FRAGMENTATION,product='Sheared crosslinked chromatin')
    supernatant=g.product('clarified_sonicate','Cleared chromatin supernatant',K.MOLECULAR);pellet=g.product('clarification_pellet','Insoluble pellet',K.WASTE)
    g.react('clarification','Centrifuge the sonicate and retain the supernatant',S.CLEANUP,((b.x,R.TEMPLATE),b.inp('clarify_conditions','Centrifugation conditions')),(supernatant,pellet));g.discard(pellet,'Discard the insoluble pellet.');b.x=supernatant
    raw=g.input('t1_beads','MyOne Streptavidin T1 beads',K.MOLECULAR);bsa=g.input('bead_bsa','0.5% BSA in PBS',K.MOLECULAR)
    prepared=g.product('capture_beads','Prepared streptavidin capture beads',K.SELECTION,chemical_state={'support':'StreptavidinT1','BSA':'Actual0.5percentblocker','probe':PROBE.copy()if route=='in_vitro'else'Bindsbio-JQ1fromsourcechromatinpreparation, notfreshbeadloadingdose'})
    prep_ports=((raw,R.TEMPLATE),(bsa,R.STRUCTURAL),b.inp('bead_preparation_conditions','PBS with 0.5% BSA'))+(((probe,R.STRUCTURAL),)if route=='in_vitro'else())
    if route=='in_vitro':
        loaded=g.product('probe_loaded_beads','T1 beads loaded with bio-JQ1',K.MOLECULAR)
        g.react('prepare_beads','Load the beads with 200 µM bio-JQ1 for 6 h',S.BINDING,prep_ports,(loaded,),changes_molecule=False)
        unbound=g.product('unbound_loading_probe','Bead washes containing free probe',K.WASTE)
        g.react('bead_loading_wash','Wash the loaded beads four times in PBS with 0.5% BSA',S.CLEANUP,((loaded,R.TEMPLATE),b.inp('loading_wash_bsa','BSA in the wash buffer',K.MOLECULAR,R.STRUCTURAL),b.inp('loading_wash_conditions','PBS wash buffer')),(prepared,unbound));g.discard(unbound,'Remove free probe with the washes.')
    else:g.react('prepare_beads','Block streptavidin beads in PBS with 0.5% BSA',S.BINDING,prep_ports,(prepared,),changes_molecule=False)
    bound=g.product('captured_chromatin','Bead-bound ligand and associated chromatin',K.MOLECULAR,chemical_state={'biotin_streptavidin':'Affinitycaptureclass','probe_target':'NoncovalentBETbindingclass','protein_DNA':'Sourcefixedchromatinclasses','exact_occupancy':'unassembled'});unbound=g.product('unbound_chromatin','Unbound sonicate',K.WASTE)
    g.react('capture','Streptavidin retains bio-JQ1 and its associated chromatin',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(prepared,R.SELECTION)),(bound,unbound));g.discard(unbound,'Remove the unbound fraction.');b.x=bound
    wash_source = 'Associated PMC4189815 Methods, in vivo and in vitro JQ1 bead recovery'
    capture_washes = (
        ('capture_sonication_wash_1', 'First sonication-buffer wash', 'Sonication buffer'),
        ('capture_sonication_wash_2', 'Second sonication-buffer wash', 'Sonication buffer'),
        ('capture_high_salt_wash', 'High-salt sonication-buffer wash', 'Sonication buffer with 500 mM NaCl'),
        ('capture_licl_wash', 'LiCl wash', 'LiCl wash buffer'),
        ('capture_tris_wash', 'Final Tris–EDTA wash', 'Tris with 0.1 mM EDTA'),
    )
    for key, label, buffer in capture_washes:
        conditions = g.input(key + '_buffer', buffer, K.CONDITION)
        retained = g.product(key + '_kept', 'Bead-associated preparation after ' + label.lower(),
                             K.MOLECULAR, chemical_state=bound.chemical_state)
        excluded = g.product(key + '_excluded', 'Removed liquid from ' + label.lower(), K.WASTE)
        g.react(key, label, S.CLEANUP, ((b.x, R.TEMPLATE), (conditions, R.CONDITION)),
                (retained, excluded), source=wash_source, changes_molecule=False)
        g.discard(excluded, 'Separated wash liquid; molecular recovery remains unassigned.')
        g.declare_reviewed_scope((key, conditions.id), wash_source)
        b.x = retained
    eluate=g.product('protein_dna_eluate','Eluted protein–DNA complexes',K.MOLECULAR);residual=g.product('residual_beads','Residual streptavidin beads',K.MOLECULAR)
    g.react('elute','Elute in 10% SDS at 65°C for 15 min',S.EXTRACTION,((b.x,R.TEMPLATE),b.inp('elution_conditions','50 mM Tris, pH 8, 10 mM EDTA and 10% SDS')),(eluate,residual));g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'The fate of residual beads is unassigned.'));b.x=eluate
    b.op('reverse_crosslinks','Reverse crosslinks overnight at 65°C',ports=(b.inp('reverse_conditions','65°C overnight'),),kind=S.CHEMICAL_CONVERSION,product='Eluate after crosslink reversal')
    b.op('rnase','Digest RNA with RNase',ports=(b.cat('rnase_enzyme','RNase'),),kind=S.DIGESTION)
    b.op('pk','Digest proteins with proteinase K',ports=(b.cat('proteinase_k','Proteinase K'),),kind=S.DEPROTEINIZATION)
    purification_source = 'Chem-seq Methods reference 34; Lee et al. 2006, Purification of DNA, steps 36–40'
    solvent = b.inp('dna_workup_supplies', 'Phenol, chloroform and isoamyl alcohol',
                    K.MOLECULAR, R.STRUCTURAL, inferred=True, source=purification_source)
    b.cleanup('dna_aqueous', 'INFERRED — extract and transfer the DNA-containing aqueous phase',
              ports=(solvent,))
    additives = b.inp('dna_precipitation_supplies', 'Salt, glycogen carrier and ethanol',
                      K.MOLECULAR, R.STRUCTURAL, inferred=True, source=purification_source)
    b.cleanup('dna_precipitation', 'INFERRED — precipitate DNA and retain the pellet',
              ports=(additives,))
    ethanol_wash = b.inp('dna_wash_ethanol', 'Ethanol wash solution',
                         inferred=True, source=purification_source)
    b.cleanup('dna_pellet_wash', 'INFERRED — wash the DNA pellet and remove the wash liquid',
              ports=(ethanol_wash,))
    resuspension = b.inp('dna_resuspension_buffer', 'Tris-HCl resuspension buffer',
                         inferred=True, source=purification_source)
    b.op('dna_resuspension', 'INFERRED — briefly dry and resuspend the washed pellet',
         ports=(resuspension,), kind=S.GENERIC, product='Resuspended purified DNA')
    g.declare_reviewed_scope(('dna_workup_supplies', 'dna_aqueous', 'dna_aqueous_conditions',
                              'dna_precipitation_supplies', 'dna_precipitation',
                              'dna_precipitation_conditions', 'dna_wash_ethanol',
                              'dna_pellet_wash', 'dna_pellet_wash_conditions',
                              'dna_resuspension_buffer', 'dna_resuspension'), purification_source)
    b.allocation('sequencing_allocation','Take purified DNA into library preparation')
    end_reference = "Marson et al. 2008 Supplemental Data p. 7, Sample Preparation"
    insert = Construct([Segment("Selected captured genomic fragment", "XXXX", placeholder=True)])
    repaired = g.product("repaired_precursor", "Representative blunt repaired fragment",
                         K.MOLECULAR, state=Scene.duplex(tuple(insert)), inferred=True)
    repair_enzymes = g.input("library_end_enzymes", "Solexa end-repair enzyme contribution", K.CATALYST)
    g.react("library_end_repair", "INFERRED — the captured DNA ends become blunt",
            S.END_REPAIR, ((b.x, R.TEMPLATE), (repair_enzymes, R.CATALYST)),
            (repaired,), source=end_reference)
    tail_polymerase = g.input("library_tail_polymerase", "Polymerase role for terminal dA addition",
                              K.CATALYST)
    datp = g.input("library_datp", "dATP for the single-base tail", K.MOLECULAR)
    tailed = g.product("tailed_precursor", "Representative genomic DNA with opposed 3′ dA overhangs",
                       K.MOLECULAR, inferred=True, state=dA_tailed_scene(EndPreparedDuplex(
                           insert, five_prime_phosphates=(None, None), overhang_inferred=True)))
    g.react("library_a_tail", "INFERRED — each strand gains a terminal 3′ dA",
            S.TAILING, ((repaired, R.TEMPLATE), (tail_polymerase, R.CATALYST), (datp, R.NUCLEOTIDES)),
            (tailed,), source=end_reference)
    adaptor_stock = legacy_adapter()
    finishing = g.input("ngs_finishing_inventory", "Inferred Solexa genomic DNA adapter mix",
                        K.ADAPTER, state=adaptor_stock, inferred=True, source=LIBRARY_SOURCE)
    ligase = g.input("library_ligase", "Library DNA ligase", K.CATALYST)
    template = g.product("ligated_precursor", "Linker-ligated genomic DNA",
                         K.MOLECULAR, state=ligated_reference(tailed.state, adaptor_stock),
                         inferred=True)
    g.react("ngs_finishing", "INFERRED — forked Solexa adapters join both DNA ends", S.LIGATION,
            ((tailed, R.TEMPLATE), (finishing, R.STRUCTURAL), (ligase, R.CATALYST)),
            (template,), source=end_reference, geometry=AdapterLigationGeometry.known(
                "cohesive", tailed.state, finishing.state,
                statement="A separate copy of the inferred adapter supplies a 3′ dT at each genomic 3′ dA end.",
                contact_pairs=tuple((finishing.state.overhangs[0], end)
                                    for end in tailed.state.overhangs)))
    g.declare_reviewed_scope(("library_end_enzymes", "library_end_repair", "library_tail_polymerase",
                              "library_datp", "library_a_tail", "library_ligase"), end_reference)
    forward_oligo = inferred_oligo("Genomic PCR primer 1.1", TRUSEQ_P5_FULL, "p5")
    reverse_oligo = inferred_oligo("Genomic PCR primer 2.1", SOLEXA_PCR2, "p7")
    forward = g.input("library_forward", forward_oligo.name, K.OLIGO,
                      state=forward_oligo, inferred=True, source=LIBRARY_SOURCE)
    reverse = g.input("library_reverse", reverse_oligo.name, K.OLIGO,
                      state=reverse_oligo, inferred=True, source=LIBRARY_SOURCE)
    polymerase = g.input("library_polymerase", "Library PCR polymerase", K.CATALYST)
    reverse_copy = PrimerExtension(
        Construct(template.state.strands["top"].segs), reverse_oligo, len(reverse_oligo),
        "Primer 2.1 pairs across the adapter arm and the adjacent genomic dA.")
    forward_copy = PrimerExtension(
        reverse_copy.product("First strand copied with primer 2.1"), forward_oligo,
        len(TRUSEQ_READ1),
        "The 3′ end of primer 1.1 pairs with the copied Read 1 arm. Its 5′ extension adds P5.")
    amplicon = forward_copy.product("Inferred amplified Solexa library")
    amplified = g.product("amplified_library", "Chem-seq PCR library before size selection",
                         K.LIBRARY, state=Scene.duplex(amplicon.segments), inferred=True)
    sample = "GEO GSM1078906, InVivo_Chemseq_JQ1S_20mins, extraction protocol"
    matched = route == 'in_vivo'
    g.react("library_pcr", "INFERRED — PCR amplifies the adapter-bearing library", S.PCR,
            ((template, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST)), (amplified,), source=sample if matched else LIBRARY_SOURCE,
            geometry=StrandPCRGeometry(
                template.state,
                (PCRStrandContact("top", reverse.id, reverse_oligo, reverse_copy.anneal_nt),),
                "Inferred legacy geometry. Primer 2.1 binds a ligated strand. "
                "Primer 1.1 binds the daughter copied from it."))
    g.annotate(DetailView(
        "library_pcr", "INFERRED — primer 1.1 binds the daughter strand",
        forward_copy.statement + " " + LIBRARY_SOURCE, state=forward_copy.rows()))
    selection_source = sample if matched else end_reference
    window = "150–300 bp agarose band" if matched else "size-selected agarose band"
    gel = g.input("library_size_gel", f"Select DNA in the {window}", K.SELECTION,
                  source=selection_source)
    selected_band = g.product("selected_library_band", "Agarose band containing the selected DNA",
                              K.MOLECULAR, state=amplified.state, inferred=True)
    excluded = g.product("library_size_excluded", "Fractions outside the selected gel band", K.WASTE)
    g.react("library_size_selection", f"The {window} is retained" if matched else
            f"INFERRED — the {window} is retained",
            S.SELECTION, ((amplified, R.TEMPLATE), (gel, R.SELECTION)), (selected_band, excluded),
            changes_molecule=False, source=selection_source)
    g.discard(excluded, "Only the selected band proceeds to purification.")
    library = g.product("library", "Representative purified size-selected DNA library", K.LIBRARY,
                        state=selected_band.state, inferred=True)
    recovery_waste = g.product("library_recovery_excluded", "Removed gel and purification fractions", K.WASTE)
    g.react("library_band_recovery", "Purify DNA from the isolated band" if matched else
            "INFERRED — purify DNA from the isolated band",
            S.CLEANUP, ((selected_band, R.TEMPLATE),), (library, recovery_waste),
            changes_molecule=False, source=selection_source)
    g.discard(recovery_waste, "Gel purification waste; DNA recovery and its distribution are unassigned.")
    g.declare_reviewed_scope(("amplified_library", "library_size_gel", "library_size_selection",
                              "library_band_recovery"), selection_source)
    if matched:
        acquisition_source = "Original GEO GSM1078906 and SRA SRX226004/SRR675382"
        platform = g.input("hiseq_2000", "Illumina HiSeq 2000", K.CONDITION,
                           source=acquisition_source)
        loaded = g.product("loaded_library", "Recovered DNA presented for the matched source run",
                           K.LIBRARY,state=library.state,inferred=library.inferred)
        g.react("load_library", "Present the size-selected library for acquisition", S.GENERIC,
                ((library,R.TEMPLATE),(platform,R.CONDITION)),(loaded,),
                changes_molecule=False,source=acquisition_source)
        g.declare_reviewed_scope((platform.id,"load_library",loaded.id),acquisition_source)
        library = loaded
    if matched:
        read1 = sp.custom("Read 1", "Solexa Genomic DNA sequencing primer",
                          TRUSEQ_READ1, "Inferred stock assignment from " + LIBRARY_SOURCE)
        plan = SequencingPlan(library=amplicon, primers=(read1,), acquired_roles=("Read 1",),
                              limitation="The historical Solexa orders support the inferred primer "
                                         "site. Study primer stock and index acquisition remain open.",
                              deposited_reads=(DEPOSIT,))
    else:
        plan = SequencingPlan(limitation="The selected sample's gel window, instrument, run length "
                              "and index acquisition remain open. The 26-base acquisition in Marson "
                              "et al. describes that precedent's run.")
    g.sequence(library, plan)
    reviewed_inventory(g,route)
    return g

def selftest():
    import xml.etree.ElementTree as ET
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=protocol_graph();v=preparation_graph('in_vitro')
    c.raises('Rejectsourcebranchmerging',lambda:preparation_graph('psoralen'))
    c('In-vivodrugentersactualsimultaneousfix',a.steps['drug_fix'].inputs[1].material,'bio_jq1')
    c('Noexvivodrugloadingininvivo',any(x.material=='bio_jq1'for x in a.steps['prepare_beads'].inputs),False)
    c('Invitrodrugentersbeadloading',any(x.material=='bio_jq1'for x in v.steps['prepare_beads'].inputs),True)
    c('Invitronofreshdrugincellfix',any(x.material=='bio_jq1'for x in v.steps['fix'].inputs),False)
    c('Actualpreloadedbeadswashedbeforecapture',v.steps['bead_loading_wash'].inputs[0].material,'probe_loaded_beads')
    c('Noimaginedinvivopreblockwash','bead_loading_wash'in a.steps,False)
    c('BSAismolecularnotcondition',a.materials['bead_bsa'].kind,K.MOLECULAR)
    c('Captureusesproducedselectionstock',a.steps['capture'].inputs[1].material,'capture_beads')
    c('Crosslinkreversalusesactualeluate',a.steps['reverse_crosslinks'].inputs[0].material,'protein_dna_eluate')
    c('Residualbeadfateexplicit','residual_beads'in a.terminals,True)
    c('NGSusesactualDNAallocation',a.steps['library_end_repair'].inputs[0].material,'sequencing_allocation_selected')
    c('Noimaginedpool',any(s.kind==S.POOL for s in a.steps.values()),False)
    c('Delegated PCR uses pre-PCR linker-ligated DNA',a.steps['library_pcr'].inputs[0].material,'ligated_precursor')
    p=sources_root()/HERE.parent.name/'nbt.2776_PMC4189815.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1038/nbt.2776')):
        t=p.read_text()
        c('ActualAMtitlediffers','Genome-wide determination of drug localization'in t,True)
        c('Source10percentSDSliteral','10% SDS at 65'in t,True)
        c('Sourceactual2x10power8sample','2×108 cells per sample'in t,True)
        c('Source200uMbeadloading','200 μM biotinylated drug'in t,True)
    archive = Source(p.with_name("sra-SRR675382-full.xml"), DEPOSIT.source_url)
    if have(c, archive, label="Matched Chem-seq archive"):
        root = ET.parse(archive.path)
        run = root.find(f".//RUN[@accession='{DEPOSIT.accession}']")
        stats = run.find("Statistics")
        read, = stats.findall("Read")
        c("Matched archive stores one fixed-length Read 1 at every spot",
          (run.get("alias"), stats.get("nreads"), read.get("count") == stats.get("nspots"),
           int(read.get("average")), read.get("stdev")),
          ("GSM1078906_r1", "1", True, DEPOSIT.reads[0][1], "0"))
    c('Reviewedin-vivopublicationinventory',a.publication_problems(),[])
    c('Reviewedin-vitropublicationinventory',v.publication_problems(),[])
    a.input('unreviewed_added_stock','Regression-only unreviewed input',K.CONDITION)
    c('Unreviewedinventorycannotautopublish',any('unreviewed_added_stock' in issue and 'source-inventory' in issue for issue in a.publication_problems()),True)
    c.report()

PAGE_FILE = 'chem_seq.html'
def render_page():
    from page import head, info
    from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
    from protocol_views import assemble_page

    graph = protocol_graph().require_publishable()
    adapter = graph.materials["ngs_finishing_inventory"].state
    forward = graph.materials["library_forward"].state
    reverse = graph.materials["library_reverse"].state
    plan = graph.sequencing["loaded_library"]
    deposit, = plan.deposited_reads
    read, bases = deposit.reads[0]
    return assemble_page(graph, [
        head("Chem-seq — bio-JQ1 chromatin capture"),
        '<div class="wrap" data-protocol-complete="true"><h1>Chem-seq</h1>',
        AnnotationSlot.INTRO,
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Bio-JQ1 captures chromatin through its associated proteins. '
        'Read 1 maps the recovered DNA back to the genome.</p>',
        sp.diagram(plan.library, plan.primers, caption="INFERRED — Read 1 enters the captured genomic DNA",
                   short_labels=True),
        sp.read_spec_table(
            [sp.read_spec(read, f"{bases} stored bases", "Genomic DNA recovered "
                          "with bio-JQ1-associated chromatin", "include")],
            'The matched MM1.S sample was sequenced single-end on HiSeq 2000.'),
        f'<p>{plan.limitation} <a href="{deposit.source_url}">Matched run {deposit.accession}</a> · '
        '<a href="#solexa-orders">Solexa oligo orders</a></p>',
        '<h2>From captured chromatin to the selected library</h2>',
        '<p>Streptavidin retains the biotinylated ligand and its associated chromatin. '
        'The retained fraction yields purified DNA after elution, crosslink reversal '
        'and digestion of RNA and protein.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "selected_library_band", stop_steps={"sequencing_allocation"}),
            caption="Purified captured DNA to the size-selected Solexa library"),
        '<details><summary>Full capture, DNA recovery and library preparation</summary>',
        info('The capture workflow follows the published Online Methods, which agree with the associated author manuscript. '
             '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC4189815/">Anders et al. manuscript</a>'),
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details id="solexa-orders"><summary>Solexa adapter and primer orders</summary>',
        '<p>The cited preparation repairs fragment ends, adds a single dA, and uses '
        'linker-mediated PCR before selecting a 150–300 bp band. The matched Chem-seq '
        'record agrees on the PCR cycle count and selection window. The oligo orders '
        'below are the historical Illumina reference. Their assignment to the study is inferred. '
        f'<a href="{MARSON_SUPPLEMENT}#page=7">Marson et al. Supplemental Data</a> · '
        f'<a href="{OLIGO_URL}">Illumina legacy genomic DNA orders</a></p>',
        oligo("Adapter strand with 3′ dT and genomic Read 1 primer order", adapter.strands["long"].segs),
        oligo("5′-phosphorylated adapter strand", adapter.strands["short"].segs, five="5′-P-"),
        oligo(forward.name, forward.segments),
        oligo(reverse.name, reverse.segments),
        '</details>',
        '<details><summary>Primer 1.1 contact on the first PCR copy</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<p><a href="01_chem-seq.html">Source notes and remaining questions</a></p></div>',
    ])


if __name__=='__main__':selftest()
