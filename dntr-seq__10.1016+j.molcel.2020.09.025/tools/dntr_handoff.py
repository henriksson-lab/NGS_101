"""Private DNTR-seq model of the paired mammalian library inputs."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))

from protocol_graph import (
    Disposition,
    InputRole,
    MaterialKind,
    ProtocolGraph,
    SourceItem,
    StepKind,
    Terminal,
)

SOURCE = 'Zachariadis et al. Molecular Cell (2020), STAR Methods pp. e2–e3'


def protocol_graph():
    graph = ProtocolGraph('DNTR-seq host DNA and mRNA library inputs', authority=SOURCE,
                          representation='published_instance')
    cell = graph.input('cell', 'One sorted mammalian cell in its original well',
                       MaterialKind.BIOLOGICAL, primary=True)
    lysis = graph.input('lysis_buffer', 'Cell lysis buffer', MaterialKind.CONDITION)
    primer = graph.input('oligo_dt', 'Oligo-dT primer present in the initial lysis mix',
                         MaterialKind.OLIGO)
    ercc = graph.input('ercc', 'Independent ERCC RNA spike-in in the lysis mix',
                       MaterialKind.MOLECULAR)
    lysate = graph.product('lysed_cell', 'Cytosolic lysate and intact nucleus in one well',
                           MaterialKind.BIOLOGICAL)
    graph.react('lyse', 'Release cytosol while preserving the nucleus', StepKind.EXTRACTION,
                ((cell, InputRole.TEMPLATE), (lysis, InputRole.CONDITION),
                 (primer, InputRole.STRUCTURAL), (ercc, InputRole.STRUCTURAL)),
                (lysate,), source=SOURCE)

    transfer = graph.input('transfer', 'Centrifugation and aspiration above the well bottom',
                           MaterialKind.CONDITION)
    cytosol = graph.product('cytosol', 'Cytosolic aliquot in the receiving well plate',
                            MaterialKind.MOLECULAR)
    nucleus = graph.product('nuclear_fraction', 'Retained nucleus and residual material in the original well',
                            MaterialKind.BIOLOGICAL)
    graph.react('fractionate', 'Transfer cytosolic lysate; retain the nucleus in the original well',
                StepKind.SPLIT, ((lysate, InputRole.TEMPLATE), (transfer, InputRole.CONDITION)),
                (cytosol, nucleus), changes_molecule=False, source=SOURCE)

    proteinase = graph.input('proteinase_k', 'Proteinase K for nuclear lysis',
                             MaterialKind.CATALYST)
    released_dna = graph.product('released_dna', 'Accessible genomic DNA with proteolysis products',
                                 MaterialKind.MOLECULAR)
    graph.react('release_dna', 'Release genomic DNA from the retained nuclear fraction',
                StepKind.DEPROTEINIZATION,
                ((nucleus, InputRole.TEMPLATE), (proteinase, InputRole.CATALYST)),
                (released_dna,), source=SOURCE)
    graph.mark_terminal(Terminal(cytosol.id, Disposition.UNRESOLVED,
                                 'Cytosolic input to the mRNA preparation.'))
    graph.mark_terminal(Terminal(released_dna.id, Disposition.UNRESOLVED,
                                 'Genomic input to the DNA preparation.'))
    graph.add_source_item(SourceItem(
        'pending_library_sources', 'Published Table S4, study-era detailed protocol and cited Smart-Seq2 procedure',
        'This partial graph covers the fraction handoff before the delegated library chemistry.',
    ))
    return graph


def selftest():
    from checks import Check

    graph = protocol_graph()
    checks = Check()
    checks('Both fractions derive from the same pre-transfer well',
           graph.steps['fractionate'].outputs, ('cytosol', 'nuclear_fraction'))
    checks('DNA preparation uses the retained nucleus',
           graph.steps['release_dna'].inputs[0].material, 'nuclear_fraction')
    checks('The transferred cytosol stays separate from nuclear proteolysis',
           graph._consumers['cytosol'], [])
    checks('Partial graph remains private', bool(graph.publication_problems()), True)
    checks.report()


if __name__ == '__main__':
    selftest()
