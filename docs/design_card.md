# Design card: quasarmap (readmapping)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pbmm2 | 0.000 | 0.000 |
| winnowmap | 0.062 | 0.250 |
| strobealign | 0.071 | 0.250 |
| minimap2 | 0.045 | 0.250 |
| snap-aligner | 0.400 | 1.000 |
| bwa-mem2 | 0.000 | 0.000 |
| lra | 0.100 | 0.250 |
| nextgenmap | 0.435 | 1.000 |
| dragmap | 0.125 | 0.500 |
| ngmlr | 0.435 | 1.000 |
| bowtie2 | 0.125 | 0.500 |

snap-aligner, nextgenmap and ngmlr explain the largest share of this tool's components alone (1.000).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 5 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.667.

The reference tools score 0.000 to 1.000 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pbmm2 1.000, winnowmap 0.036, strobealign 0.250, minimap2 0.062, snap-aligner 0.222, bwa-mem2 0.125, lra 0.062, nextgenmap 0.000, dragmap 0.143, ngmlr 0.222, bowtie2 0.119. Each reference is scored against the other 10 references and this tool against all 11, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| reference_index | A sorted fixed-length seed-key/position array, narrowed by a direct-address prefix directory and searched by lower bounds, returns the positions of an exact seed key. | No method fits literally: kmer_position_table specifies a hash or direct-address table from seed keys to position lists, whereas this structure binary-searches sorted full seed keys within prefix buckets; the direct-address directory addresses prefixes rather than full seed keys. suffix_array_or_tree belongs to full_text_index and requires arbitrary-length substring search, which this fixed-length seed array does not provide. The prefix directory and packing are not additional components. |
| paired_end_handling | Retained mate-candidate combinations are ranked by the sum of their seed-window votes plus a fixed orientation-and-distance bonus, with independent placement when a mate lacks candidates or the improper-pair fallback applies. | No method fits literally: additive_pair_score requires mate alignment scores, but these are seed-vote scores without base alignment. concordance_rules requires acceptance by user-set geometry ranges, whereas fixed geometry supplies a graded ranking bonus and improper placements remain possible. joint_candidate_intersection requires distance-based intersection before alignment; this program evaluates the retained Cartesian product without alignment. No estimated insert-size distribution, fragment chaining or mate rescue runs. |
| alignment_selection | The program reports one placement per read or mate, selecting the highest vote score with coordinate ordering for singles and the first visited maximum joint score for pairs, with no explicit strand tie-break for otherwise equal single candidates. | No multi_mapping_policy method fits selection of a single best placement with coordinate or visitation-order ties: ties are not pseudo-random, alternatives are not marked secondary by read-span overlap, and all hits are not reported. Pair-score construction is recorded separately in paired_end_handling; this entry concerns the reporting and tie policy. |
| mapping_quality | Single-placement confidence is a capped sum of best seed-vote support and a nonnegative best-minus-runner-up vote margin, also used for a lone mapped mate and independent-pair fallback. | No method fits literally: best_vs_second_best_score specifies alignment scores, while chain_score_ratio_with_anchor_count specifies primary and secondary chains and anchor counts. These scores are diagonal-window vote counts, with neither base alignment nor chains. The calculation is neither a candidate posterior nor a trained predictor; unlisted cannot repair a mismatch at the method level. |
| mapping_quality | Selected pairs receive a shared capped confidence computed from a fixed offset plus the nonnegative margin between the two highest joint vote-plus-geometry scores, when that calculation is defined. | No method fits literally because this margin uses joint seed-vote and geometry scores, not alignment scores or chain scores; it is not a probability model or learned predictor. This differs from the single-placement heuristic in both scoring unit and functional form. The extraction reports signed overflow when a sole proper combination leaves the runner-up at INT_MIN, so confidence for that case is not reliably defined. |

Slots in which the mapping found no component: reference_index, base_level_alignment, paired_end_handling, split_and_structural_alignment, alignment_selection, mapping_quality.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 92 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ce899c85f2ec.
- Reference library: readmapping_sota_v1 (pbmm2, winnowmap, strobealign, minimap2, snap-aligner, bwa-mem2, lra, nextgenmap, dragmap, ngmlr, bowtie2).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
