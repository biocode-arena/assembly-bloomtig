# Design card: bloomtig (assembly)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| metamdbg | 0.217 | 0.500 |
| metaflye | 0.100 | 0.167 |
| metaspades | 0.190 | 0.333 |
| myloasm | 0.222 | 0.500 |
| megahit | 0.429 | 0.500 |

metamdbg, myloasm and megahit explain the largest share of this tool's components alone (0.500).

## Outside the library

RUS is 0.333: the slot-weighted share of this tool's components whose method no reference tool uses.

The reference tools score 0.125 to 0.533 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: metamdbg 0.528, metaflye 0.429, metaspades 0.533, myloasm 0.398, megahit 0.125. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.333, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| graph_model | `graph_model/de_bruijn_graph/single_k_de_bruijn/unlisted` | published_in_field | Velvet (Zerbino and Birney 2008) builds its graph for one k-mer length, and Ray Meta (Boisvert et al. 2012) is run with one k-mer size (31 in the benchmark of Nurk et al. 2017). | microasm.cpp:23-28; microasm.cpp:69-71; microasm.cpp:294-305; microasm.cpp:299-299; microasm.cpp:308-319; microasm.cpp:313-313 |

## Not measured

No unmapped items.

Slots in which the mapping found no component: sequence_overlap_detection, graph_simplification, coverage_model, strain_and_variant_handling, consensus_and_polishing, scaffolding.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 138 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 cc7de9fb3df4.
- Reference library: assembly_sota_v1 (metamdbg, metaflye, metaspades, myloasm, megahit).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
