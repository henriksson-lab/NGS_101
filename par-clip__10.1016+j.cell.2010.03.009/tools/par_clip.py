"""Original PAR-CLIP front end; no guessed library adapters or mutation chemistry."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Segment,feature
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph, MaterialKind, InputRole, StepKind, Terminal, Disposition
SOURCE = 'Hafner et al. 2010 doi:10.1016/j.cell.2010.03.009, Methods PAR-CLIP (JATS205)'
SAMPLE_SOURCE = "Authors' GEO GSM545206 extraction protocol, 4SU IGF2BP1 in HEK293"



def rna(name):
    return Construct([Segment(name, '[variable 4SU-labelled RNA]', placeholder=True)], name=name)


def protocol_graph():
    g = ProtocolGraph('PAR-CLIP — HEK293 IGF2BP1 library', authority=SOURCE,
                      representation='published_instance')
    sample = g.input('labelled_cells', 'HEK293 cells expressing tagged IGF2BP1 and labelled with 4SU',
                     MaterialKind.BIOLOGICAL, primary=True)
    uv = g.input('uv365', '365 nm UV irradiation', MaterialKind.CONDITION)
    crosslinked = g.product('crosslinked_rnp', '4SU-containing RNA crosslinked to RBP',
                            MaterialKind.MOLECULAR, state=rna('crosslinked RNA'))
    g.react('crosslink', 'Irradiate live 4SU-labelled cells at 365 nm', StepKind.CROSS_LINKING,
            ((sample, InputRole.TEMPLATE), (uv, InputRole.CONDITION)), (crosslinked,))
    nt1 = g.input('rnase_t1', 'RNase T1', MaterialKind.CATALYST)
    trimmed = g.product('trimmed_rnp', 'RNase-T1-trimmed crosslinked RNA–protein complexes',
                        MaterialKind.MOLECULAR, state=rna('trimmed RNA'))
    g.react('digest_rna', 'NP40 lysis and RNase T1 digestion', StepKind.DIGESTION,
            ((crosslinked, InputRole.TEMPLATE), (nt1, InputRole.CATALYST)), (trimmed,))
    antibody = g.input('anti_flag', 'anti-FLAG Protein G Dynabeads', MaterialKind.SELECTION)
    nt2=g.input('rnase_t1_onbead','Fresh source RNaseT1 added ON immunoprecipitate; dose unassigned',MaterialKind.CATALYST)
    ip = g.product('ip_rnp', 'immunoprecipitated FLAG/HA-tagged RBP–RNA complexes',
                   MaterialKind.MOLECULAR, state=rna('immunopurified RNA'))
    reject = g.product('ip_waste', 'unretained lysate and wash material', MaterialKind.WASTE)
    g.react('immunoprecipitate', 'Anti-FLAG immunoprecipitation and on-bead RNase T1 digestion',
            StepKind.AFFINITY_CAPTURE, ((trimmed, InputRole.TEMPLATE),
                                      (antibody, InputRole.SELECTION), (nt2, InputRole.CATALYST)), (ip, reject))
    g.discard(reject, 'Immunoprecipitation flow-through and wash fractions')
    cip = g.input('cip', 'calf intestinal alkaline phosphatase', MaterialKind.CATALYST)
    dephos = g.product('dephosphorylated', 'dephosphorylated complex-associated RNA',
                      MaterialKind.MOLECULAR, state=rna('dephosphorylated RNA'))
    g.react('dephosphorylate', 'CIP dephosphorylation on beads', StepKind.DEPHOSPHORYLATION,
            ((ip, InputRole.TEMPLATE), (cip, InputRole.CATALYST)), (dephos,))
    pnk = g.input('pnk', 'polynucleotide kinase', MaterialKind.CATALYST)
    atp = g.input('radioactive_atp','Actual radioactive ATP molecular phosphate donor',MaterialKind.MOLECULAR)
    labelled = g.product('labelled_rnp', 'radiolabelled crosslinked RNA–protein complex',
                         MaterialKind.MOLECULAR, state=rna('radiolabelled RNA'))
    g.react('radiolabel', 'PNK and radioactive ATP label complex-associated RNA', StepKind.PHOSPHORYLATION,
            ((dephos, InputRole.TEMPLATE), (pnk, InputRole.CATALYST), (atp, InputRole.STRUCTURAL)), (labelled,))
    gel = g.input('complex_gel', 'SDS-PAGE separation', MaterialKind.SELECTION, source=SOURCE)
    electroeluted = g.product('electroeluted_rnp', 'Electroeluted protein–RNA complexes',
                               MaterialKind.MOLECULAR, state=labelled.state)
    gel_reject = g.product('gel_reject', 'Gel material outside the electroeluate', MaterialKind.WASTE)
    g.react('electroelute_complexes', 'Separate the complexes by SDS-PAGE and electroelute',
            StepKind.CLEANUP, ((labelled, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
            (electroeluted, gel_reject), changes_molecule=False, source=SOURCE)
    g.discard(gel_reject, 'Material outside the transferred electroeluate.')

    pk = g.input('proteinase_k', 'Proteinase K for the electroeluate', MaterialKind.CATALYST)
    digest = g.product('digested_electroeluate', 'RNA and proteinase K digestion products',
                       MaterialKind.MOLECULAR, state=rna('RNA retained during digestion'))
    g.react('digest_electroeluate', 'Digest the electroeluate with proteinase K',
            StepKind.DEPROTEINIZATION, ((electroeluted, InputRole.TEMPLATE), (pk, InputRole.CATALYST)),
            (digest,), source=SOURCE)

    solvent = g.input('acidic_phenol', 'Acidic phenol/chloroform', MaterialKind.CONDITION, source=SOURCE)
    aqueous = g.product('aqueous_rna', 'RNA-bearing aqueous fraction',
                        MaterialKind.MOLECULAR, state=digest.state)
    phases = g.product('excluded_extraction_phases', 'Other extraction phases', MaterialKind.WASTE)
    g.react('extract_rna', 'Transfer the RNA-bearing aqueous fraction', StepKind.EXTRACTION,
            ((digest, InputRole.TEMPLATE), (solvent, InputRole.CONDITION)),
            (aqueous, phases), changes_molecule=False, source=SOURCE)
    g.discard(phases, 'Other phases remain outside the selected aqueous fraction.')

    ethanol = g.input('rna_recovery_ethanol', 'Ethanol precipitation', MaterialKind.CONDITION, source=SOURCE)
    recovered = g.product('recovered_rna', 'Precipitated RNA recovered for library preparation',
                           MaterialKind.MOLECULAR, state=aqueous.state)
    residue = g.product('rna_recovery_residue', 'Precipitation supernatant', MaterialKind.WASTE)
    g.react('recover', 'Recover the RNA by ethanol precipitation', StepKind.CLEANUP,
            ((aqueous, InputRole.TEMPLATE), (ethanol, InputRole.CONDITION)),
            (recovered, residue), changes_molecule=False, source=SOURCE)
    g.discard(residue, 'The precipitated RNA supplies the selected library preparation.')
    inherited_library_trace(g,recovered)
    g.declare_reviewed_scope(('rnase_t1_onbead',),SOURCE)
    g.declare_reviewed_scope(('labelled_cells','uv365','crosslink','rnase_t1','digest_rna','anti_flag',
                             'immunoprecipitate','cip','dephosphorylate','pnk','radioactive_atp',
                             'radiolabel','complex_gel','electroelute_complexes','proteinase_k',
                             'digest_electroeluate','acidic_phenol','extract_rna',
                             'rna_recovery_ethanol','recover'), SOURCE)
    return g.require_publishable()


def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('RNA recovery is consumed by actual downstream library generation','recovered_rna' in tuple(p.material for p in g.steps['ligate_three'].inputs),True)
    c('source-qualified DNA finish passes normal gate',g.publication_problems(),[])
    ports=lambda i:tuple(p.material for p in g.steps[i].inputs)
    c('sequencing material is actual produced DNA',g.materials['library_loaded'].chemical_state['polymer'],'DNA')
    c('DNA produced by typedPCR',g.steps['library_pcr'].kind,StepKind.PCR)
    c('DNA produced after actual reverse transcription',g.steps['library_rt'].kind,StepKind.REVERSE_TRANSCRIPTION)
    c('RT carries source primer from elution','retained_carrier' in ports('library_rt'),True)
    c('RT does not re-add carrier stock','reverse_carrier' in ports('library_rt'),False)
    c('PCR has actual molecular nucleotide supplies','library_pcr_nucleotides' in ports('library_pcr'),True)
    c('untransferred cDNA remains accounted',g.terminals['pcr_template_rest'].disposition,Disposition.UNRESOLVED)
    c('ancestral polymer applicability marked inferred',all(g.materials[i].inferred for i in ('three_adapter','five_adapter','reverse_carrier','pcr_forward','pcr_reverse')),True)
    from checks import Source,have
    from storage import sources_root
    source=Source(sources_root()/LIBRARY_FOLDER/LIBRARY_FILE,LIBRARY_SOURCE)
    if have(c,source,label='Inherited library original'):
        text=''.join(source.path.read_text().split())
        c('whole ancestral forward ordering',FORWARD in text,True)
        c('whole ancestral reverse ordering',REVERSE in text,True)
        c('whole ancestral RNA5 ordering',(RA5 if BARCODED else ''.join('r'+b for b in RA5)) in text,True)
        c('whole ancestral activated blockedDNA3 ordering',('rAppTCACT'+COMMON3+'-L' if BARCODED else 'App'+COMMON3+'-L') in text,True)
    c('fresh source on-bead RNaseT1','rnase_t1_onbead' in ports('immunoprecipitate'),True)
    c('old lysate RNaseT1 not re-added','rnase_t1' in ports('immunoprecipitate'),False)
    c('radiolabel ATP molecular donor',g.materials['radioactive_atp'].kind,MaterialKind.MOLECULAR)
    plan = g.sequencing["library_loaded"]
    c("historical primer orders supply both observed library boundaries",
      (plan.library.top().startswith(FORWARD), plan.library.top().endswith(COMMON3)),
      (True, True))
    c("the cited read-entry reference ends next to the RNA-derived insert",
      sp.locate(plan.library, SOLEXA_READ).reads_from, "RNA-derived insert")
    c("conditional gel recovery passes the same PCR product to sequencing",
      g.materials["library_loaded"].state is g.materials["library_amplified"].state, True)
    c.report()



LIBRARY_FOLDER='doi_10.1016+j.ymeth.2007.09.009'
LIBRARY_FILE='j.ymeth.2007.09.009_PMC2847350.html.txt'
BARCODED=False
PAGE_FILE='par_clip.html'
NOTE_FILE='01_par_clip.html'
PAGE_TITLE='PAR-CLIP'
LIBRARY_SOURCE='Hafner2008 doi:10.1016/j.ymeth.2007.09.009, associatedAMPMC2847350 Solexa table/ligation/RT/PCR; explicitly cited by 2010 Methods 205'
READ_LIMIT = ("The six IGF2BP1 deposit runs are single end on the Illumina Genome Analyzer. "
              "Their deposited base counts average 32 bases per read in each run. "
              "The 2010 texts state neither the cycle schedule nor the loaded sequencing primer.")

PAGE_SOURCE = ('<a href="https://doi.org/10.1016/j.cell.2010.03.009">Hafner et al. 2010</a>, '
               'the cited 2008 Solexa method and <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM545206">'
               'the original IGF2BP1 study sample</a>.')
PAGE_LIMITS='4SUoccupancy/crosslinking and backgroundRNA are not uniform. The T→C sequencing signature is not a literal conversion of every RNAU toC. The6SG/G→A route is separate. Source QKI oligo mutation controls are distinct from the selected cellular-RBP preparation, not invented paired-control lysates. Exact source2010 adapter/enzyme variants, defining chemistry supplement and tables remain unreconciled; cited2008 WT/K227Qalternatives are not silently resolved. No finalVOR or full-component equivalence/absence claim.'

# Source-owned common-core inheritance only. No study barcode/variant/run defaults.
# References are inferred by constructor: target-study exact applicability remains open.
import illumina as il
import seqprimers as sp
from chemdraw import Scene, revcomp
from protocol_model import role
from protocol_graph import MaterialKind as K,InputRole as R,StepKind as S,SequencingPlan
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_views import SequencingReadout, assemble_page
from page import head,info
RA5=il.TRUSEQ_SMALL_RNA_RA5.replace('T','U')
REVERSE=il.P7[:21]  # Whole historical source primer verified, not modern full P7.
COMMON3=revcomp(REVERSE)
FORWARD='AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA'
SOLEXA_READ = sp.custom("Read 1", "Solexa 5′ adapter read-entry reference",
                        RA5.replace("U", "T"), LIBRARY_SOURCE,
                        "The cited Solexa procedure places the sequencing site in the RNA 5′ adapter.")

def reagent_reference(name,body,*,inferred=True):
    return Construct([Segment(name,body,inferred=inferred)],name='INFERRED inherited source reference: '+name)

def library_end_scene(three=True):
    sc=Scene()
    if three:
        body=three_reference()
        sc.strand('adapter',list(body),label='INFERRED Hafner 2008 Solexa DNA 3′ adapter',mod5='App',mod3='L (blocked)')
        sc.strand('rna',[role('eligible RNA3OH substrate class; residual ends unassigned')],label='INFERRED eligible class only',mod3='OH')
        sc.ligation_end('adapter',list(body)[0].name,kind='single-strand',polarity='5-prime',owner='adapter')
        sc.ligation_end('rna','eligible RNA3OH substrate class; residual ends unassigned',kind='single-strand',polarity='3-prime',owner='substrate')
    else:
        sc.strand('adapter',list(reagent_reference('RNA5 adapter',RA5)),label='INFERRED ancestral RNA5adapter',mod3='OH')
        sc.strand('rna',[role('adapter-bearing eligible RNA5P class')],label='INFERRED eligible class only',mod5='P')
        sc.ligation_end('adapter','RNA5 adapter',kind='single-strand',polarity='3-prime',owner='adapter')
        sc.ligation_end('rna','adapter-bearing eligible RNA5P class',kind='single-strand',polarity='5-prime',owner='substrate')
    return sc

def three_reference(*,inferred=True):
    parts=[]
    if BARCODED:
        parts.append(Segment('unassigned source pentamer','N'*5,placeholder=True,inferred=inferred,feature=feature('hydro_sample','sample_index','whitelist',whitelist='Hafner2012 twenty adapters; actual member unassigned')))
    parts.append(Segment('ancestral adapterDNA body',COMMON3,inferred=inferred))
    return Construct(parts,name='INFERRED ancestral adapter family, not assigned actual study member')

def inherited_library_trace(g,source_rna):
    """Actual source-positive DNA producer; inherited core, not whole-recipe identity."""
    def recover(i,x,label,carrier=None):
        c=g.input(i+'_conditions',label,K.CONDITION)
        y=g.product(i+'_rna','Recovered source adapter-bearing RNA class; yield/carryover unassigned',K.MOLECULAR,state=x.state)
        waste=g.product(i+'_removed','Source physical recovery rejects; composition unassigned',K.WASTE)
        ports=[(x,R.TEMPLATE),(c,R.CONDITION)]
        if carrier:ports.append((carrier,R.STRUCTURAL))
        outputs=[y,waste]
        if carrier:
            retained=g.product('retained_carrier','Carrier 3′ PCR primer kept in the same tube to prime reverse transcription',K.OLIGO,state=carrier.state,inferred=True)
            outputs.append(retained)
        g.react(i,label,S.CLEANUP,ports,outputs);g.discard(waste,'Physical source-guide recovery; no full contaminant removal or study-specific schedule inferred.')
        return y
    adapter=g.input('three_adapter','INFERRED Hafner 2008 Solexa preadenylated, 3′-blocked DNA 3′ adapter (GEO GSM545206: Solexa adapter sets)',K.ADAPTER,state=three_reference(),chemical_state={'5prime':'source App activating group','3prime':'source L blocker; 2012 aminohexyl, 2008 aminolinker/blocker'},inferred=True)
    ligase3=g.input('ligase3',('Source2012 Rnl2(1–249)K227Q reference; target-study exact enzyme/dose applicability unassigned' if BARCODED else 'Truncated Rnl2 or Rnl2 K227Q (Hafner 2008 permits either; the 2010 Cell Methods do not name one)'),K.CATALYST)
    buffer3=g.input('ligase3_buffer','ATP-free ligation buffer with DMSO (Hafner 2008)',K.CONDITION)
    linked_three = Scene()
    fragment = role("Selected IGF2BP1-associated RNA fragment")
    linked_three.strand("ligated RNA", [fragment, *three_reference()],
                        label="Inferred Solexa 3′-adapter product", mod3="L (blocked)")
    a3=g.product('rna_three_adapter','RNA with the Solexa 3′ adapter',K.MOLECULAR,
                 state=linked_three,inferred=True,source=SAMPLE_SOURCE)
    g.react('ligate_three','INFERRED reagent reference — source-inherited RNA3adapter ligation',S.LIGATION,((source_rna,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase3,R.CATALYST),(buffer3,R.CONDITION)),(a3,),geometry=AdapterLigationGeometry.known('single-strand',library_end_scene(),statement='Ancestral AppDNA5donor/blocked3end and eligible RNA3OH class; the 2010 texts do not reprint the adapter.'))
    a3=recover('recover_three',a3,'Gel and ethanol recovery of the 3′-adapter product (Hafner 2008)')
    five=g.input('five_adapter','INFERRED ancestral RNA5adapter reference; no modern tail extension',K.ADAPTER,state=reagent_reference('RNA5 adapter',RA5),inferred=True)
    ligase5=g.input('ligase5','T4 RNA ligase 1 (Hafner 2008)',K.CATALYST)
    atp5=g.input('five_atp','ATP for the RNA 5′-adapter ligation (Hafner 2008)',K.MOLECULAR)
    buffer5=g.input('five_buffer','RNA 5′-ligation buffer with DMSO (Hafner 2008)',K.CONDITION)
    linked = Scene()
    linked.strand("ligated RNA", [*five.state,fragment,*three_reference()],
                  label="Inferred RNA flanked by both historical adapters", mod3="L (blocked)")
    a5=g.product('rna_two_adapters','RNA with both Solexa adapters',K.MOLECULAR,state=linked,
                 inferred=True,source=SAMPLE_SOURCE)
    g.react('ligate_five','INFERRED reagent reference — source-inherited RNA5adapter ligation',S.LIGATION,((a3,R.TEMPLATE),(five,R.STRUCTURAL),(ligase5,R.CATALYST),(atp5,R.STRUCTURAL),(buffer5,R.CONDITION)),(a5,),geometry=AdapterLigationGeometry.known('single-strand',library_end_scene(False),statement='Ancestral RNA5adapter3OH accepts eligible RNA5P; exact target-study occupied junction unassembled.'))
    carrier=g.input('reverse_carrier','INFERRED Hafner 2008 Solexa 3′ PCR primer added as carrier during gel elution of the ligation product',K.OLIGO,state=reagent_reference('reverse primer',REVERSE),inferred=True)
    recovered=recover('recover_five',a5,'Source-guide RNA5ligation-product gel elution/ethanol recovery with reverse primer carrier; retained components same tube',carrier)
    retained_carrier = g.materials["retained_carrier"]
    contact = Scene()
    contact.strand("ligated reference", [
        role("RNA insert"), *three_reference(),
    ], mod3="L (blocked)")
    contact.anneal("retained carrier primer", list(retained_carrier.state), to="ligated reference",
                   pair=("reverse primer", "ancestral adapterDNA body"),
                   label="INFERRED — carrier primer annealed for reverse transcription")
    g.annotate(DetailView(recovered.id, "INFERRED — Solexa carrier primer contact before RT",
                          "The cited Solexa orders pair throughout the 21-base DNA adapter body. "
                          "The 3′ block is on the adapter. The Cell Methods and GEO record name the Solexa adapter sets without reprinting them; the 2010 Supplement (PMC NIHMS195398, behind the PMC download gate) is the remaining study-specific source.",
                          state=contact))
    rt=g.input('library_rt_enzyme','SuperScript III reverse transcriptase (Hafner 2008)',K.CATALYST)
    nt=g.input('rt_nucleotides','dNTPs for reverse transcription',K.MOLECULAR)
    inherited_cdna = Scene()
    copied_five = revcomp(five.state.top().replace('U', 'T'))
    inherited_cdna.strand('inherited first cDNA', [
        *retained_carrier.state.segments,
        role('Copied host RNA interval', inferred=True),
        Segment('Copied Solexa RNA5 body', copied_five, inferred=True),
    ], label='INFERRED — productive first strand through the cited Solexa adapters')
    inherited_cdna.strand('original RNA', [role('Adapter-bearing RNA template and other RT material')],
                          label='Co-present RNA before hydrolysis')
    cdna=g.product('library_cdna','RT-produced DNA plus RNA template and reaction mixture',
                   K.MOLECULAR,state=inherited_cdna,
                   chemical_state={'polymer':'DNA component in RNA/cDNA mixture',
                                   'source_production':'RNA→DNA reverse transcription'})
    g.react('library_rt','Actual source-inherited reverse transcription produces cDNA; INFERRED carrier-primer reference',S.REVERSE_TRANSCRIPTION,((recovered,R.TEMPLATE),(retained_carrier,R.STRUCTURAL),(rt,R.CATALYST),(nt,R.STRUCTURAL)),(cdna,))
    koh=g.input('library_koh','KOH/Tris alkaline RNA hydrolysis after RT (Hafner 2008)',K.CONDITION)
    hydrolysed = Scene()
    retained_dna = cdna.state.strands['inherited first cDNA']
    hydrolysed.strand('inherited first cDNA', retained_dna.segs, label=retained_dna.label)
    hydrolysed.strand('hydrolysate', [role('RNA fragments and possible residual template')],
                       label='Co-present after alkaline hydrolysis')
    hydro=g.product('library_hydrolysate','cDNA plus RNA hydrolysis products',K.MOLECULAR,
                    state=hydrolysed,chemical_state={'polymer':'DNA component plus RNA hydrolysate'})
    g.react('library_rna_hydrolysis','Source-inherited postRT RNA hydrolysis; keep digestion products in mixture',S.CHEMICAL_CONVERSION,((cdna,R.TEMPLATE),(koh,R.CONDITION)),(hydro,))
    acid=g.input('library_neutralization','HCl neutralization before PCR (Hafner 2008)',K.CONDITION)
    neutral=g.product('neutral_cdna','Neutralized source cDNA-containing mixture',K.MOLECULAR,state=hydro.state,chemical_state=hydro.chemical_state)
    g.react('library_neutralize','Source-inherited neutralization before DNA amplification',S.QUENCHING,((hydro,R.TEMPLATE),(acid,R.CONDITION)),(neutral,))
    aliquot=g.product('pcr_template','cDNA aliquot transferred into PCR',K.MOLECULAR,state=neutral.state,chemical_state=neutral.chemical_state)
    rest=g.product('pcr_template_rest','Untransferred neutralized cDNA stock, if any; amount/future use unassigned',K.MOLECULAR,state=neutral.state)
    g.react('library_pcr_transfer','Source cDNA template contribution and remainder',S.SPLIT,((neutral,R.TEMPLATE),),(aliquot,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No whole-stock consumption or invented remaining amount.'))
    f=g.input('pcr_forward','INFERRED Hafner 2008 Solexa 5′ PCR primer (printed order; historical Solexa P5-type end)',K.OLIGO,state=reagent_reference('historical forward',FORWARD),inferred=True)
    r=g.input('pcr_reverse','INFERRED Hafner 2008 Solexa 3′ PCR primer (printed order), fresh PCR addition',K.OLIGO,state=reagent_reference('historical reverse',REVERSE),inferred=True)
    pol=g.input('library_pcr_enzyme','Taq DNA polymerase (Hafner 2008)',K.CATALYST)
    pcrnt=g.input('library_pcr_nucleotides','dNTPs for PCR',K.MOLECULAR)
    magnesium = g.input('library_pcr_magnesium',
                        'MgCl₂ in the cited Taq PCR (Hafner 2008)',
                        K.CONDITION, source=LIBRARY_SOURCE, inferred=True)
    template_site = RA5.replace("U", "T")
    footprint = max(
        length for length in range(1, len(template_site) + 1)
        if template_site.startswith(FORWARD[-length:])
    )
    geometry = StrandPCRGeometry(
        aliquot.state, (PCRStrandContact("inherited first cDNA", f.id, f.state, footprint),),
        "The cited Solexa forward primer pairs to the copied RNA 5′ adapter.",
        template_id=aliquot.id)
    first, = geometry.bindings()
    first_copy = first.product("Forward PCR copy of the adapter-flanked RNA")
    reverse = PrimerExtension(first_copy, r.state, len(REVERSE),
                              "The reciprocal historical primer binds the copied blocked adapter body.")
    # Keep the known historical primer orders as printed. The legacy RNA 5′
    # adapter sequences complete the forward primer's truncated read arm.
    reference = Construct([
        Segment("Historical Solexa 5′ extension", FORWARD[:-footprint], inferred=True),
        Segment("Copied RNA 5′ adapter", template_site, "r1", inferred=True),
        role("RNA-derived insert", inferred=True),
        Segment("Historical Solexa 3′ end", COMMON3, "p7", inferred=True),
    ], name="Inferred historical Solexa library")
    observed = "".join("?" if part.is_role_token() else part.top for part in first_copy)
    expected = "".join("?" if part.is_role_token() else part.top for part in reference)
    reverse_copy = reverse.product()
    reverse_bases = "".join("?" if part.is_role_token() else part.top for part in reverse_copy)
    if observed != expected or reverse_bases != revcomp(expected):
        raise ValueError("Both historical primer copies must support the inferred Solexa duplex")
    state = Scene.duplex(reference.segments, label=reference.name,
                         unpaired=tuple(part.name + "'" for part in reference if part.is_role_token()))
    amplified = g.product("library_amplified", "Inferred adapter-flanked PCR duplex",
                          K.MOLECULAR, state=state,
                          chemical_state={"polymer": "DNA", "source_production": "RNA→RTcDNA→PCRDNA"})
    g.react("library_pcr", "Amplify the cDNA using the cited historical Solexa primer reference",
            S.PCR, ((aliquot,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(pol,R.CATALYST),
                    (pcrnt,R.STRUCTURAL),(magnesium,R.CONDITION)), (amplified,),
            geometry=geometry, source=LIBRARY_SOURCE)
    g.annotate(DetailView("library_pcr", "Reverse primer on the copied 3′ adapter",
                          reverse.statement, state=reverse))
    solvent = g.input('library_finish_solvent', 'Phenol/chloroform in the cited guide',
                      K.CONDITION, source=LIBRARY_SOURCE)
    aqueous = g.product('library_finish_aqueous', 'Aqueous fraction carrying amplified library DNA',
                        K.MOLECULAR, state=amplified.state, chemical_state=amplified.chemical_state,
                        inferred=True, source=LIBRARY_SOURCE)
    extraction_residue = g.product('library_finish_extraction_residue', 'Other extraction phases',
                                   K.WASTE, inferred=True, source=LIBRARY_SOURCE)
    g.react('library_finish_extract', 'Reference workup — extract the PCR product with phenol/chloroform',
            S.EXTRACTION, ((amplified,R.TEMPLATE),(solvent,R.CONDITION)),
            (aqueous,extraction_residue), source=LIBRARY_SOURCE)
    g.discard(extraction_residue, 'The reference extraction transfers the aqueous DNA fraction.')
    ethanol = g.input('library_finish_ethanol', 'Ethanol precipitation in the cited guide',
                      K.CONDITION, source=LIBRARY_SOURCE)
    library = g.product('library', 'Sequenced PCR-derived DNA library class after recovery',
                        K.LIBRARY, state=amplified.state, chemical_state=amplified.chemical_state)
    precipitation_residue = g.product('library_finish_residual', 'Separated precipitation supernatant',
                                      K.WASTE, inferred=True, source=LIBRARY_SOURCE)
    g.react('library_finish', 'Reference workup — precipitate and recover amplified DNA',
            S.CLEANUP, ((aqueous,R.TEMPLATE),(ethanol,R.CONDITION)),
            (library,precipitation_residue), source=LIBRARY_SOURCE,
            reason='Hafner 2008 step 28 specifies this PCR-product recovery. The selected '
                   'PAR-CLIP library settings and use of downstream marker-specific workups remain open.')
    g.discard(precipitation_residue, 'The reference precipitation retains pelleted DNA.')
    gel = g.input("library_insert_gel", "NuSieve agarose and Illustra GFX recovery",
                  K.SELECTION, source=SAMPLE_SOURCE)
    selected = g.product("library_selected", "Recovered insert-bearing library",
                         K.LIBRARY,state=library.state,chemical_state=library.chemical_state)
    off_size = g.product("library_off_size", "Adapter dimers and other gel fractions",
                         K.WASTE, source=SAMPLE_SOURCE)
    g.react("select_library_insert", "Gel-recover the longer library band when insertless products appear",
            S.SELECTION, ((library,R.TEMPLATE),(gel,R.SELECTION)), (selected,off_size),
            changes_molecule=False,source=SAMPLE_SOURCE)
    g.discard(off_size, "Outside the selected band in the represented gel-recovery route.")
    g.declare_reviewed_scope((gel.id,"select_library_insert",selected.id), SAMPLE_SOURCE)
    loaded=g.product('library_loaded','Selected actual sequencing-library DNA contribution; loading amount unassigned',K.LIBRARY,state=library.state,chemical_state=library.chemical_state)
    remaining=g.product('library_remaining','Untransferred source DNA library stock, if any; amount/future use unassigned',K.LIBRARY,state=library.state)
    g.react('library_loading','Source DNA sequencing contribution and stock remainder',S.SPLIT,((selected,R.TEMPLATE),),(loaded,remaining));g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Actual loading quantities unassigned.'))
    g.sequence(loaded, SequencingPlan(library=reference, primers=(SOLEXA_READ,),
                                     acquired_roles=("Read 1",), read_uses={"Read 1":"include"},
                                     limitation=READ_LIMIT))
    g.declare_reviewed_scope(LIBRARY_SCOPE,LIBRARY_SOURCE)

LIBRARY_SCOPE=('three_adapter','ligase3','ligase3_buffer','ligate_three','recover_three_conditions','recover_three','five_adapter','ligase5','five_atp','five_buffer','ligate_five','reverse_carrier','recover_five_conditions','recover_five','library_rt','library_rt_enzyme','rt_nucleotides','library_cdna','library_koh','library_rna_hydrolysis','library_neutralization','library_neutralize','library_pcr_transfer','pcr_forward','pcr_reverse','library_pcr_enzyme','library_pcr_nucleotides','library_pcr_magnesium','library_pcr','library_finish_solvent','library_finish_extract','library_finish_ethanol','library_finish','library','library_loading','library_loaded','library_remaining')

def render_page():
    from chemdraw import protocol_graph_panels

    graph = protocol_graph().require_publishable()
    return assemble_page(graph, (
        head(PAGE_TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{PAGE_TITLE}</h1>',
        '<p>Locate contacts between RNA-binding proteins and endogenous cellular RNA '
        'using the 4-thiouridine crosslink signature. '
        '<a href="https://doi.org/10.1016/j.cell.2010.03.009">Hafner et al. (2010)</a>.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>The route starts with native cellular RNA fragments recovered after '
        'crosslinking, trimming and immunopurification. The cited Solexa preparation '
        'adds the adapters and copies the RNA into cDNA for PCR.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("library_amplified", "recovered_rna"),)),
        SequencingReadout(
            "library_loaded",
            caption="Inferred library from the historical Solexa orders",
            note="The cited adapter places the compatible sequencing contact just before "
                 "the RNA-derived insert. T-to-C mismatches can identify 4SU-crosslinked "
                 "positions when compared with background.",
        ).render(graph),
        AnnotationSlot.SEQUENCING,
        '<details><summary>Inherited Solexa components, crosslink controls and source limits</summary>',
        info(PAGE_SOURCE),
        info(PAGE_LIMITS),
        info('INFERRED — the 2010 Cell Methods and GEO GSM545206 cite the Hafner 2008 Solexa adapter sets and do not reprint '
             'them; the 2010 Supplement (PMC NIHMS195398, behind the PMC download gate) was not read. The displayed ancestral reagent polymers are '
             'source-verified references. The inspected defining and predecessor texts are author '
             'manuscripts. Full equivalence to the publisher version remains open.'),
        '<p>INFERRED source-family 3DNA adapter: '
        + ('unassigned pentamer + ' if BARCODED else '') + COMMON3
        + '; 5′App and terminal L block retained. '
        + ('The family has twenty pentamer sample identifiers; no Ad01 is assigned to this study.'
           if BARCODED else 'Hafner 2008 permits truncated Rnl2 or K227Q; the 2010 Methods do not say which was used.') + '</p>',
        '<p>RNA5 adapter: '+RA5+'<br>Historical PCR forward: '+FORWARD
        +'<br>Historical PCR reverse / source carrier: '+REVERSE+'</p>',
        '<p>The cited 2008 protocol describes phenol/chloroform extraction and ethanol '
        'precipitation after PCR. Study-specific settings, marker removal, controls and pooling '
        'remain open.</p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{NOTE_FILE}">Research notes</a></p></div>',
    ), collapse_detail_views=True)

if __name__=='__main__':selftest()
