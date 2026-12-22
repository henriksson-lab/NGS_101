"""SNU-seq owns its pulse-label selection and two dated kit references."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp, MolecularState, Workflow, workflow_panel
from pcr import PCRGeometry
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind, Terminal, AnnotationSlot, DetailView)
from protocol_model import role

TITLE="SNU-Seq — single-nucleotide-resolution 4sU sequencing"
NOTES="01_snu_seq.html"
SOURCE=('Defining source: <a href="https://doi.org/10.1093/nar/gkag652">Gerlevik et al., NAR (2026)</a>, original Supplementary Methods; '
        '<a href="https://www.lexogen.com/wp-content/uploads/2018/06/012UG036V0130_QuantSeq-IonTorrent.pdf">2018 Ion guide</a> and '
        '<a href="https://www.lexogen.com/wp-content/uploads/2021/08/015UG009V0260_QuantSeq_Illumina_2021-08-16.pdf">2021 FWD guide</a>, conditional references.')
SUMMARY=("RNA containing pulse-incorporated 4sU is enriched using reversible HPDP-biotin capture, recovered with DTT and polyadenylated with bacterial PAP. "
         "Two platform-specific QuantSeq routes use oligo(dT) first-strand synthesis, RNA removal and random-primed second-strand synthesis before PCR.")
CAVEAT=("The graph begins with recovered pulse-labelled total RNA and selects the 2026 +bPAP SNU route without intentional sonication. "
        "Labelled molecules may include pre-existing RNA tracts. Optional rRNA-depletion and no-bPAP/no-4sU controls are distinct variants. "
        "INFERRED — displayed Ion Torrent and Illumina FWD endpoints apply dated manufacturer architectures as conditional references; "
        "actual study guide revisions, ordered kit primers and barcode/index members remain unassigned. Exact RNA lengths are unknown. The copied poly(A) runs directly into the 3′ adapter arm; public Ion reads (GSE179306) show about 15 A there, and the FWD oligo(dT) length is not disclosed. "
        "Reads proceed towards the poly(A) end; reaching the native endpoint depends on insert, read length and processing.")
PCR_PRIMER_EXCEPTIONS = {
    "ion_pcr": "Gerlevik et al. 2026 Supplementary Methods reports Lexogen preparation "
               "and 13 PCR cycles. The June 2018 Ion guide supplies a conditional library "
               "architecture. The study does not identify its ordered PCR primers.",
    "fwd_pcr": "Gerlevik et al. 2026 Supplementary Methods reports Lexogen preparation "
               "and 13 PCR cycles. The August 2021 FWD guide supplies a conditional library "
               "architecture. The study does not identify its ordered PCR primers.",
}
PCR_CYCLES=13
READ_CYCLES=100
SEQ_PRIMERS=()
FINAL_LIBRARY=None
READ_SPECS=(sp.read_spec("Read 1",READ_CYCLES,"Ion reference: TCAG–inline barcode–CGAT then RNA; FWD reference: RNA towards poly(A). Native endpoint reach is conditional.","include"),
            sp.read_spec("Index 1 (i7)",None,"Ion has no separate index read in the dated guide; FWD study index acquisition/member unassigned","undetermined"))
SEQUENCING_ENDING=("The 2026 supplement reports single-end 100-nt sequencing (SR100): Ion Chef/Ion Proton or Lexogen Illumina NextSeq 2000. "
                   "Poly(A) trimming and aligned-read 3′ coverage are computational operations; they do not establish that every acquired read reaches a native RNA end.")
ION_A="CCATCTCATCCCTGCGTGTCTCCGACTCAG"
ION_P1="ATCACCGACTGCCCATAGAGAGGAAAGCGGAGGCGTAGTGG"
ION_SPACER="CGAT"


def state(name,*parts):
    return Construct([role(p) for p in parts],name=name)


def ion_library(*,inferred=True):
    return Construct([
        Segment("Ion A arm",ION_A,"p5",inferred=inferred),
        role("inline barcode, source family 9–11 nt",tag="cbc",molecular_feature=feature("ion_inline_sample","sample_index","unknown"),inferred=inferred),
        Segment("post-barcode spacer",ION_SPACER,inferred=inferred),
        role("variable copied RNA near its native 3-prime end"),
        # GSE179306 SRR15130589 (PL_SNU_WT, Ion Proton): reads that keep P1 show 12-18 A
        # directly before ATCACCGACTGCCC; P1-trimmed reads end in A runs with mode 15-16.
        Segment("copied oligo(dT) poly(A); about 15 A in Ion reads (13–18, homopolymer calls imprecise)","A"*15,inferred=True),
        Segment("Ion P1 arm",ION_P1,"p7",inferred=inferred)],name="INFERRED — 2018 Ion Torrent library reference")


def fwd_library(*,inferred=True):
    return Construct([
        Segment("P5-side cap",il.P5[:-4],"p5",inferred=inferred),
        Segment("FWD Read 1 site",il.TRUSEQ_READ1,"r1",inferred=inferred),
        role("variable copied RNA near its native 3-prime end"),
        Segment("copied oligo(dT) poly(A); FWD primer length not disclosed","AAAA...AAAA",placeholder=True,inferred=True),
        Segment("FWD opposite adapter arm",revcomp(il.TRUSEQ_READ2),"r2",inferred=inferred),
        Segment("reference i7 family",'N'*6,"cbc",placeholder=True,inferred=inferred,
                feature=feature("fwd_i7_sample","sample_index","unknown",note="dated guide's six-base family, not selected study member")),
        Segment("P7-side cap",il.P7_RC,"p7",inferred=inferred)],name="INFERRED — 2021 Illumina FWD library reference")


ION_LIBRARY=ion_library()
FWD_LIBRARY=fwd_library()
FWD_R1=sp.custom("Read 1","FWD guide printed Read 1 primer",il.TRUSEQ_READ1,"Lexogen 015UG009V0260 Appendix G; conditional guide assignment")
EXTRA_MOLECULAR_STATES=(("Ion Torrent reference endpoint",ION_LIBRARY,"INFERRED — source-known 2018 architecture, conditional study assignment; no barcode member or physical sequencing primer selected."),
                        ("Illumina FWD reference endpoint",FWD_LIBRARY,"INFERRED — source-known 2021 single-i7 architecture, conditional study assignment; optional UMI/UDI modules not selected."))

def quantseq_capture_window(*, extended=False):
    """Illustrative pairing window with the actual tail and primer lengths left open."""
    sc = Scene()
    sc.strand('PAP RNA', [role('RNA body and preceding tail'),
                          Segment('poly(A) window','A' * 8, inferred=True)],
              label='INFERRED — terminal window of an artificial poly(A) tail')
    primer = [role('kit 5′ primer handle', inferred=True),
              Segment('oligo(dT) window','T' * 8,inferred=True)]
    unpaired = ['kit 5′ primer handle']
    if extended:
        primer.append(role('RNA-derived first-strand extension', inferred=True))
        unpaired.append('RNA-derived first-strand extension')
    sc.anneal('kit RT primer', primer,
              to='PAP RNA', pair=('oligo(dT) window','poly(A) window'),
              unpaired=tuple(unpaired),
              label=('INFERRED — first cDNA with retained RNA template' if extended
                     else 'oligo(dT) contact; total primer length unassigned'))
    return sc


def quantseq_second_strand(first_cdna):
    """Retain the first-strand primer window; limit pairing to the copied interior."""
    first_parts = first_cdna.strands['first cDNA'].segs
    sc = Scene()
    sc.strand('first cDNA', [*first_parts[:-1],
                             Segment('RNA-derived DNA window','X'*20,placeholder=True)],
              label='INFERRED — first cDNA after RNA removal')
    sc.anneal('second cDNA', [
        role('random-primed handle and boundary', inferred=True),
        Segment('copied cDNA window','x'*20,placeholder=True),
        role('opposite end beyond selected window', inferred=True)],
        to='first cDNA',pair=('copied cDNA window','RNA-derived DNA window'),
        unpaired=('random-primed handle and boundary','opposite end beyond selected window'),
        label='INFERRED — random-primed second strand')
    return sc


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    reviewed=[]
    def inp(id,label,kind,**kw):
        m=g.input(id,label,kind,**kw);reviewed.append(id);return m
    def prod(id,label,kind=MaterialKind.MOLECULAR,**kw):return g.product(id,label,kind,**kw)
    def react(id,label,kind,inputs,outputs,**kw):
        reviewed.append(id);g.react(id,label,kind,inputs,outputs,**kw)
    pool=Scene()
    pool.strand('pulse_labelled',[role('RNA with pulse-incorporated 4sU, potentially including pre-existing tracts')],label='label-containing RNA population')
    pool.strand('without_label',[role('RNA without pulse-installed label')],label='RNA without pulse label')
    pool.strand('independent_spike', [role('Thio-labelled RNA control prepared separately by IVT')],
                label='Independent spike-in RNA; selected control identity unassigned')
    rna=inp('total_rna','recovered total RNA after 4sU pulse and source spike-in addition',MaterialKind.BIOLOGICAL,primary=True,
            state=pool)
    hpdp=inp('hpdp','EZ-Link HPDP-biotin',MaterialKind.MOLECULAR)
    hpdp_condition=inp('hpdp_condition','source HPDP reaction incubation',MaterialKind.CONDITION)
    labelled=prod('biotinylated','HPDP-biotinylated pulse-labelled RNA within the RNA pool')
    react('biotinylate','Biotinylate incorporated 4sU thiols',StepKind.CHEMICAL_CONVERSION,
          ((rna,InputRole.TEMPLATE),(hpdp,InputRole.STRUCTURAL),(hpdp_condition,InputRole.CONDITION)),(labelled,))
    preclean=inp('pre_capture_cleanup','phase-lock chloroform extraction and isopropanol recovery',MaterialKind.CONDITION)
    cleaned=prod('cleaned','RNA recovered before affinity capture')
    preclean_waste=prod('preclean_waste','non-retained extraction/precipitation fractions',kind=MaterialKind.WASTE)
    react('remove_free_biotin','Clean RNA before streptavidin capture',StepKind.CLEANUP,
          ((labelled,InputRole.TEMPLATE),(preclean,InputRole.CONDITION)),(cleaned,preclean_waste))
    g.discard(preclean_waste,'The source proceeds with recovered RNA; exact composition of discarded cleanup fractions remains unassigned.')
    beads=inp('streptavidin','µMACS streptavidin beads/columns and source wash',MaterialKind.SELECTION)
    bound=prod('bound','column-associated biotinylated RNA')
    flow=prod('flowthrough','non-retained RNA and wash fractions',MaterialKind.WASTE)
    react('capture','Capture biotinylated RNA and wash the column',StepKind.AFFINITY_CAPTURE,
          ((cleaned,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(bound,flow))
    g.discard(flow,'The selected library route proceeds with RNA released from the column; the discarded flow-through is not asserted to be all and only old RNA.')
    dtt=inp('dtt','DTT molecular reducing reagent for labelled-RNA release',MaterialKind.MOLECULAR)
    release_program=inp('release_program','Source5min wait between two100µl DTT elutions; not a fresh reducing-reagent dose',MaterialKind.CONDITION)
    eluate=prod('eluate','DTT-eluted RNA containing pulse-incorporated label')
    column=prod('column_after_elution','column/beads after elution; residual contents unassigned')
    react('release','Release labelled RNA with DTT',StepKind.CHEMICAL_CONVERSION,
          ((bound,InputRole.TEMPLATE),(dtt,InputRole.STRUCTURAL),(release_program,InputRole.CONDITION)),(eluate,column))
    g.mark_terminal(Terminal(column.id,Disposition.UNRESOLVED,'Remaining column contents and downstream disposal are unassigned; no quantitative elution efficiency is asserted.'))
    recovery=inp('rna_recovery','miRNeasy recovery with on-column DNase I',MaterialKind.CONDITION)
    recovered=prod('recovered','recovered enriched RNA',state=state('enriched RNA','intact source RNA containing pulse-incorporated 4sU'))
    rna_waste=prod('rna_recovery_waste','non-retained RNA-column cleanup fractions',kind=MaterialKind.WASTE)
    react('recover_rna','Recover RNA and remove DNA contamination',StepKind.CLEANUP,
          ((eluate,InputRole.TEMPLATE),(recovery,InputRole.CONDITION)),(recovered,rna_waste))
    g.discard(rna_waste,'Non-retained column fractions are excluded from the recovered RNA; molecular composition is unassigned.')
    pap=inp('bpap','NEB E. coli poly(A) polymerase',MaterialKind.CATALYST)
    atp=inp('atp','ATP for bacterial polyadenylation',MaterialKind.MOLECULAR)
    tailed=prod('tailed','bPAP-tailed source RNA',state=state('PAP-tailed RNA','variable source RNA with retained native 3-prime boundary','artificial poly(A) tail, unknown length'))
    react('polyadenylate','Add artificial poly(A) tails to enriched RNA',StepKind.TAILING,
          ((recovered,InputRole.TEMPLATE),(pap,InputRole.CATALYST),(atp,InputRole.STRUCTURAL)),(tailed,))
    precipitation=inp('post_pap_cleanup','post-PAP isopropanol precipitation with 1/10 volume sodium acetate and GlycoBlue; pellet resuspended in water',MaterialKind.CONDITION)
    pap_rna=prod('pap_rna','recovered PAP-tailed RNA',state=tailed.state)
    pap_waste=prod('post_pap_waste','non-retained post-PAP precipitation supernatant',kind=MaterialKind.WASTE)
    react('recover_tailed','Recover polyadenylated RNA before kit preparation',StepKind.CLEANUP,
          ((tailed,InputRole.TEMPLATE),(precipitation,InputRole.CONDITION)),(pap_rna,pap_waste))
    g.discard(pap_waste,'The source resuspends the RNA pellet; the non-retained fraction is not assigned an exact species composition.')
    sample_qc = inp('labelled_rna_qc', 'Qubit RNA HS and either Bioanalyzer RNA Pico or TapeStation RNA HS',
                    MaterialKind.CONDITION)
    qc_aliquot = prod('labelled_rna_qc_aliquot', 'Labelled RNA analytical aliquot',
                      state=pap_rna.state)
    library_rna = prod('library_rna', 'Recovered labelled RNA retained for library preparation',
                       state=pap_rna.state)
    react('allocate_labelled_rna_qc', 'Reserve labelled RNA for quantity and quality assessment',
          StepKind.SPLIT, ((pap_rna, InputRole.TEMPLATE),),
          (qc_aliquot, library_rna), changes_molecule=False)
    assayed_rna = prod('labelled_rna_assayed', 'Measured labelled RNA analytical allocation',
                       kind=MaterialKind.QC)
    react('measure_labelled_rna', 'Measure quantity and quality of the labelled RNA',
          StepKind.GENERIC, ((qc_aliquot, InputRole.TEMPLATE), (sample_qc, InputRole.CONDITION)),
          (assayed_rna,), changes_molecule=False)
    g.mark_terminal(Terminal(assayed_rna.id, Disposition.QC,
                             'Analytical material remains separate from the prepared library.'))
    ion_rna=prod('ion_rna','Recovered labelled RNA for the Ion branch, up to 5 µL',
                 state=library_rna.state)
    fwd_rna=prod('fwd_rna','Recovered labelled RNA for the Illumina FWD branch, up to 5 µL',
                 state=library_rna.state)
    variant_source = 'Published SNU-Seq Supplementary Methods, 3′ library preparation, p. 20'
    platform = inp('platform_choice', 'Source-reported QuantSeq assignments for two preparations',
                   MaterialKind.CONDITION, source=variant_source)
    fwd_prepared = inp('fwd_independent_rna', 'Independently prepared RNA for the observed FWD route',
                       MaterialKind.MOLECULAR, state=library_rna.state, primary=True,
                       source=variant_source)
    react('platform_variants','Assign the represented RNA preparation to the Ion route',StepKind.GENERIC,
          ((library_rna,InputRole.TEMPLATE),(platform,InputRole.CONDITION)),(ion_rna,),
          changes_molecule=False,source=variant_source)
    react('assign_fwd_platform','Assign the independent RNA preparation to the FWD route',StepKind.GENERIC,
          ((fwd_prepared,InputRole.TEMPLATE),(platform,InputRole.CONDITION)),(fwd_rna,),
          changes_molecule=False,source=variant_source)

    def library_branch(prefix,substrate,final,first_label,second_label,removal_label):
        # These dated guide operations are conditional assignments to the study.
        # Keep that scope on every intermediate, rather than only the endpoint.
        def add(name,label,kind,**kw):
            kw.setdefault('inferred',True)
            return inp(prefix+'_'+name,label,kind,**kw)
        def product(name,label,**kw):
            kw.setdefault('inferred',True)
            return prod(prefix+'_'+name,label,**kw)
        def step(name,label,kind,inputs,outputs,**kw):
            if not label.startswith('INFERRED'):
                label='INFERRED dated guide assignment — '+label
            react(prefix+'_'+name,label,kind,inputs,outputs,**kw)
        primer=add('dt_primer',first_label+'; actual ordered reagent unassigned',MaterialKind.OLIGO)
        rt=add('rt_enzyme','dated guide RT enzyme mix E1',MaterialKind.CATALYST)
        first=product('first_strand','oligo(dT)-primed first-strand cDNA/RNA mixture',
                      state=quantseq_capture_window(extended=True))
        step('rt','Reverse-transcribe from the artificial poly(A) tail',StepKind.REVERSE_TRANSCRIPTION,
             ((substrate,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(first,))
        g.annotate(DetailView(prefix+'_rt','INFERRED — oligo(dT) capture window',
            'The dated guide places oligo(dT) on the artificial poly(A) tail. The pictured eight bases illustrate a local pairing window; total tail and primer lengths remain open.',
            state=quantseq_capture_window()))
        removal=add('rna_removal',removal_label,MaterialKind.CONDITION)
        cdna_view = Scene()
        cdna_view.strand('first cDNA', first.state.strands['kit RT primer'].segs,
                         label='INFERRED — first cDNA retains the primer-derived dT window')
        cdna_view.strand('RNA products', [role('RNA degradation products', inferred=True)],
                         label='Other material in the same reaction')
        cdna=product('cdna','First-strand cDNA with RNA degradation products in the same tube',
                     state=cdna_view)
        step('remove_rna','Degrade the RNA template in the first-strand reaction',StepKind.CHEMICAL_CONVERSION,
             ((first,InputRole.TEMPLATE),(removal,InputRole.CONDITION)),(cdna,))
        if prefix == 'ion':
            rs2 = add('rna_removal_2', 'Ion guide RNA Removal Solution 2', MaterialKind.CONDITION)
            prepared = product('prepared_cdna', 'Same cDNA reaction after adding RNA Removal Solution 2',
                               state=cdna.state)
            step('add_rs2', 'Add RNA Removal Solution 2 before second-strand synthesis',
                 StepKind.GENERIC, ((cdna,InputRole.TEMPLATE),(rs2,InputRole.CONDITION)), (prepared,),
                 changes_molecule=False,
                 source='Lexogen 012UG036V0130 (June 2018), RNA Removal step 7')
            cdna = prepared
        random=add('random_primer',second_label+'; full ordered strand unassigned',MaterialKind.OLIGO)
        enzyme=add('second_enzyme','dated guide second-strand DNA polymerase mix E2',MaterialKind.CATALYST)
        ds_reference = quantseq_second_strand(cdna.state)
        second_strand_mixture = deepcopy(ds_reference)
        second_strand_mixture.strand('Other reaction material', [
            role('Possible excess primer and RNA degradation products', inferred=True),
        ], label='Co-present material before magnetic cleanup')
        ds=product('double_stranded','Random-primed double-stranded DNA and retained reaction companions',
                   state=second_strand_mixture)
        step('second_strand','Random-prime the second DNA strand',StepKind.EXTENSION,
             ((cdna,InputRole.TEMPLATE),(random,InputRole.STRUCTURAL),(enzyme,InputRole.CATALYST)),(ds,))
        cleanup=add('cleanup','dated guide magnetic bead purification',MaterialKind.SELECTION)
        clean=product('clean_ds','purified double-stranded DNA',state=ds_reference)
        waste=product('cleanup_waste','non-retained cleanup fraction',kind=MaterialKind.WASTE)
        step('purify_ds','Purify DNA before PCR',StepKind.CLEANUP,
             ((ds,InputRole.TEMPLATE),(cleanup,InputRole.SELECTION)),(clean,waste))
        g.discard(waste,'Non-retained fraction is removed during the source-described bead purification; exact molecular composition is unassigned.')
        pcr_stock_components = ()
        if prefix == "fwd":
            pcr_source = "Lexogen 015UG009V0260 QuantSeq FWD guide, steps 25–28; conditional edition"
            premix = add('pcr_premix', 'PCR Mix for the FWD single-i7 comparator',
                         MaterialKind.MOLECULAR)
            p1 = product('pcr_forward', 'Forward primer contribution of the FWD PCR Mix',
                         kind=MaterialKind.OLIGO)
            remainder = product('pcr_premix_remainder', 'Other contributions of the same PCR Mix',
                                kind=MaterialKind.MOLECULAR)
            pcr_stock_components = ((remainder,InputRole.STRUCTURAL),)
            step('pcr_premix_components', 'Identify the primer contribution of the FWD PCR Mix',
                 StepKind.GENERIC, ((premix,InputRole.TEMPLATE),), (p1,remainder),
                 changes_molecule=False, source=pcr_source)
            p2 = add('pcr_reverse', 'Separate Lexogen 6 nt i7 well stock; selected member unassigned',
                     MaterialKind.OLIGO)
            polymerase = add('pcr_mix', 'Lexogen Enzyme Mix 3 for the FWD comparator',
                             MaterialKind.CATALYST)
        else:
            p1=add('pcr_forward','kit PCR forward reagent; ordered strand unassigned',MaterialKind.OLIGO)
            p2=add('pcr_reverse','kit PCR reverse/index reagent; selected ordered member unassigned',MaterialKind.OLIGO)
            polymerase=add('pcr_mix',f'kit PCR mix; 2026 source selects {PCR_CYCLES} cycles',MaterialKind.CATALYST)
        amplified=product('amplified',final.name, state=final,inferred=True,source=SOURCE+'; dated manufacturer reference assignment remains conditional')
        step('pcr',f'INFERRED — amplify using the dated platform reference; {PCR_CYCLES} source PCR cycles',StepKind.PCR,
             ((clean,InputRole.TEMPLATE),(p1,InputRole.STRUCTURAL),(p2,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST),*pcr_stock_components),(amplified,),
             geometry=PCRGeometry.unavailable(clean.state,reason='The dated guide places PCR after recovery of the random-primed duplex. The guide supports the finished architecture; exact oligo orders, selected members and occupied sites of the study precursor remain open.'))
        post_cleanup=add('post_pcr_cleanup','dated guide post-PCR magnetic purification',MaterialKind.SELECTION)
        library=product('library_before_qc',final.name,kind=MaterialKind.LIBRARY,state=final,inferred=True,source=SOURCE+'; dated guide assignment remains conditional')
        post_waste=product('post_pcr_waste','non-retained PCR cleanup fraction',kind=MaterialKind.WASTE)
        step('purify_library','INFERRED — purify the dated reference library after PCR',StepKind.CLEANUP,
             ((amplified,InputRole.TEMPLATE),(post_cleanup,InputRole.SELECTION)),(library,post_waste))
        g.discard(post_waste,'The dated guides physically remove non-retained post-PCR cleanup fractions; exact species composition is unassigned.')
        reviewed.append(library.id)
        analyzer = add('library_qc', 'Bioanalyzer DNA HS or Fragment Analyzer HS Genomic DNA',
                       MaterialKind.CONDITION, inferred=False)
        analytical = product('library_qc_aliquot', 'Library analytical aliquot', kind=MaterialKind.QC,
                             inferred=False)
        retained = product('library', final.name, kind=MaterialKind.LIBRARY, state=final)
        react(prefix+'_allocate_library_qc', 'Reserve an aliquot for library quality assessment',
              StepKind.SPLIT, ((library, InputRole.TEMPLATE),),
              (analytical, retained), changes_molecule=False)
        assayed_library = product('library_assayed', 'Measured library quality aliquot',
                                  kind=MaterialKind.QC)
        react(prefix+'_measure_library_qc', 'Measure library quality with a source-listed sizing assay',
              StepKind.GENERIC, ((analytical, InputRole.TEMPLATE), (analyzer, InputRole.CONDITION)),
              (assayed_library,), changes_molecule=False)
        g.mark_terminal(Terminal(assayed_library.id, Disposition.QC,
                                 'Source reports assessing library quality before sequencing.'))
        reviewed.append(retained.id)
        g.sequence(retained,SequencingPlan(library=final,primers=(FWD_R1,) if prefix == 'fwd' else (),acquired_roles=('Read 1',),read_lengths={'Read 1':READ_CYCLES},
                                        read_uses={'Read 1': 'extract_then_include' if prefix == 'ion' else 'include'},
                                        limitation='SR100 is source-reported; exact study primer/member assignment and native-end reach remain conditional.'))

    library_branch('ion',ion_rna,ION_LIBRARY,'Ion P1-side oligo(dT) primer','Ion A-side random second-strand primer with inline barcode',
                   'Ion guide RNA Removal Solution 1 and heat')
    library_branch('fwd',fwd_rna,FWD_LIBRARY,'Illumina Read-2-side oligo(dT) primer','FWD Read-1-side random second-strand primer',
                   'FWD guide RNA Removal Solution with heat')
    g.annotate(SourceDiscrepancy('capture','Wash salt differs between method versions',
        (SourceClaim('2026 original Supplementary Methods p18, text line338','The wash buffer contains 1 mM NaCl.'),
         SourceClaim('Dölken 2008 original Methods p1970, local text966–968','The wash buffer contains 1 M NaCl.')),
        'The declaration preserves capture and washing without choosing a salt concentration.',
        'Both printed original pages were visually inspected, in addition to their text twins.',
        'The 2026 method explicitly includes modifications. This is a source-version difference; no typographical error or corrected concentration is assumed.'))
    g.declare_reviewed_scope(tuple(reviewed),SOURCE)
    return g.require_publishable()


def walkthrough(graph):
    """Follow the source RNA through the actual Ion production spine."""
    recovered = graph.materials['recovered']
    start = Scene()
    start.strand('rna', list(recovered.state), label=recovered.label)
    workflow = Workflow(MolecularState(recovered.label, tuple(start.rows())), track_graph=False)

    def add(action, key, note):
        material = graph.materials[key]
        state = material.state
        if key == 'tailed':
            scene = Scene()
            scene.strand('rna', list(state), label=material.label)
        elif isinstance(state, Construct):
            scene = Scene.duplex(list(state), label=state.name,
                                 unpaired=tuple(part.name + "'" for part in state if part.is_role_token()))
        else:
            scene = state
        workflow.react(action, scene.rows(), name=material.label, note=note)

    add('Add a tail after the native RNA end', 'tailed',
        'PAP adds poly(A) of unassigned length to the recovered RNA.')
    add('INFERRED — copy the tailed RNA', 'ion_first_strand',
        'The dated Ion guide supplies the conditional oligo(dT) contact; occupied primer and tail lengths are unassigned.')
    add('INFERRED — remove RNA and copy the second strand', 'ion_double_stranded',
        'The guide puts the inline barcode on the random second-strand oligo.')
    add('INFERRED — amplify and recover the Ion library', 'ion_library_before_qc',
        'The source reports 13 PCR cycles. The retained library continues to sequencing after a separate quality measurement.')
    return workflow


def render_page():
    from page import head,info
    from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page
    from chemdraw import workflow_from_protocol_graph
    g = protocol_graph()
    ion_plan = g.sequencing['ion_library']
    fwd_plan = g.sequencing['fwd_library']
    parts = [
        head(TITLE), '<div class="wrap" data-protocol-complete="true"><h1>SNU-Seq</h1>',
        '<p>SNU-Seq enriches pulse-labelled endogenous RNA and adds poly(A) after '
        'the recovered RNA 3′ end. Reads that reach the added tail help locate that end.</p>',
        info(SOURCE),
        '<h2>Recovered RNA to the Ion Torrent library</h2>', workflow_panel(walkthrough(g)),
        '<p>The 2026 supplement prints 1 mM NaCl for the wash, while the predecessor '
        'prints 1 M. The graph leaves the concentration unassigned.</p>',
        '<h2>Recovered RNA to the Illumina FWD library</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'fwd_library_before_qc',
                                                  stop_steps={'assign_fwd_platform'})),
        '<details><summary>Source bounds, reagent evidence and read processing</summary>',
        info(CAVEAT), '<p>'+SEQUENCING_ENDING+'</p>',
        AnnotationSlot.INTRO, AnnotationSlot.SEQUENCING, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
    ]
    parts.extend([
        '<details><summary>Independent analytical checks</summary>',
        workflow_panel(workflow_from_protocol_graph(
            g, 'labelled_rna_assayed', stop_steps={'allocate_labelled_rna_qc'}), reference=True),
        *(f'<h3>{label} library quality</h3>' + workflow_panel(workflow_from_protocol_graph(
            g, f'{prefix}_library_assayed', stop_steps={f'{prefix}_allocate_library_qc'}), reference=True)
          for prefix, label in (('ion', 'Ion Torrent'), ('fwd', 'Illumina FWD'))),
        '</details>',
        '<details><summary>Full source preparation and both conditional platform graphs</summary>',
        WorkflowSection('Source preparation and declared platform alternatives'), '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Both platforms acquired single-end 100-base reads. Native-end coverage depends '
        'on insert length and processing. The historical vendor architectures are conditional.</p>',
        '<h3>Ion Torrent library</h3>',
        SequencingReadout(
            "ion_library", caption=EXTRA_MOLECULAR_STATES[0][2],
            note="The dated Ion guide ordinarily removes the full prefix during instrument demultiplexing.",
            reads=(SourceRead("Read 1", ion_plan.read_lengths["Read 1"],
                              "TCAG, inline barcode and CGAT before RNA-derived sequence",
                              ion_plan.read_uses["Read 1"]),),
        ).render_library(g),
        '<h3>Illumina FWD library</h3>',
        SequencingReadout(
            "fwd_library", caption=EXTRA_MOLECULAR_STATES[1][2],
            note="The FWD guide defines a six-base physical i7 family. Study index acquisition "
                 "and the selected index member are unassigned.",
            reads=(SourceRead("Read 1", fwd_plan.read_lengths["Read 1"],
                              "Starts in the copied RNA and reads toward poly(A)",
                              fwd_plan.read_uses["Read 1"]),),
        ).render_library(g),
        '</section>',
        '<p><a href="01_snu_seq.html">Source notes, kit versions and wash difference</a></p></div>',
    ])
    return assemble_page(g, parts)
