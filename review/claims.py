from functools import lru_cache

from . import annotation, cofolding, corpus, geometry, surroundings, window
from .paths import FAD_REFERENCE, IDEAL_BEND

# id, manuscript location, what it says, published value, tolerance, how to recompute it.
# Tolerance is absolute, on the same scale as the value. A claim needing a live query or a
# figure has no published scalar and is listed in NUMBERS.md instead.
CLAIMS = [
    ("C1", "Abstract", "flavin entries in the corpus",
     5380, 0, lambda: corpus.coverage()["entries"]),
    ("C2", "Abstract", "carry neither a title indication nor a state-specific identifier (%)",
     89.3, 0.05, lambda: corpus.coverage()["unannotated_pct"]),
    ("C3", "Results 2", "entries carrying any indication of state",
     576, 0, lambda: corpus.coverage()["annotated"]),
    ("C4", "Results 2", "annotated by identifier",
     215, 0, lambda: corpus.coverage()["by_identifier"]),
    ("C5", "Results 2", "annotated by title text",
     426, 0, lambda: corpus.coverage()["by_title"]),
    ("C6", "Results 2", "annotated by both routes",
     65, 0, lambda: corpus.coverage()["by_both"]),
    ("C7", "Results 2", "95%-identity clusters",
     1393, 0, lambda: corpus.cluster_coverage()["n_cluster95"]),
    ("C8", "Results 2", "30%-identity clusters",
     594, 0, lambda: corpus.cluster_coverage()["n_cluster30"]),
    ("C9", "Results 2", "annotated share per 95%-identity cluster (%)",
     12.2, 0.05, lambda: corpus.cluster_coverage()["cluster95"]),
    ("C10", "Results 2", "annotated share per 30%-identity cluster (%)",
     18.5, 0.05, lambda: corpus.cluster_coverage()["cluster30"]),
    ("C11", "Results 2", "30% clusters touched by the annotated entries",
     110, 0, lambda: corpus.concentration()[30]["observed"]),
    ("C12", "Results 2", "30% clusters expected at random",
     235.8, 1.5, lambda: corpus.concentration()[30]["expected"]),
    ("C13", "Results 2", "95% clusters touched by the annotated entries",
     170, 0, lambda: corpus.concentration()[95]["observed"]),
    ("C14", "Results 2", "95% clusters expected at random",
     354.2, 2.0, lambda: corpus.concentration()[95]["expected"]),
    ("C15", "Results 3", "titles reporting a reduced flavin",
     185, 0, lambda: annotation.misencoding()["titles_reporting_reduced"]),
    ("C16", "Results 3", "of those, filed under an identifier that does not encode reduction",
     124, 0, lambda: annotation.misencoding()["without_reduced_identifier"]),
    ("C17", "Results 3", "misencoded share (%)",
     67, 0.5, lambda: annotation.misencoding()["pct"]),
    ("C18", "Results 4", "Spearman rho, deposition year against annotation",
     0.015, 0.001, lambda: annotation.deposition_year_trend()["rho"]),
    ("C19", "Results 4", "its p-value",
     0.27, 0.005, lambda: annotation.deposition_year_trend()["p"]),
    ("C20", "Table A in S1 Text", "unannotated share, narrowest word list (%)",
     89.59, 0.01, lambda: _wording("narrowest")),
    ("C21", "Table A in S1 Text", "unannotated share, published word list (%)",
     89.29, 0.01, lambda: _wording("published")),
    ("C22", "Table A in S1 Text", "unannotated share, plus dihydro (%)",
     83.70, 0.01, lambda: _wording("dihydro")),
    ("C23", "Text A in S1 Text", "entries added by three further text fields",
     18, 0, lambda: annotation.extra_text_fields()["new_hits"]),
    ("TB1", "Text B in S1 Text", "measured entries filed under the reduced identifier",
     160, 0, lambda: geometry.n5_adducts()["n"]),
    ("TB2", "Text B in S1 Text", "of those, covalent N5 adducts",
     4, 0, lambda: geometry.n5_adducts()["n_adducts"]),
    ("TB3", "Text B in S1 Text", "bend of the most bent adduct, 3ITG (deg)",
     31.09, 0.005, lambda: geometry.n5_adducts()["most_bent_adduct"]),
    ("TB4", "Text B in S1 Text",
     "median bend of the reduced-identifier entries without the adducts (deg)",
     13.29, 0.005, lambda: geometry.n5_adducts()["median_without_adducts"]),
    ("TB5", "Text B in S1 Text", "30%-identity families the adducts belong to",
     1, 0, lambda: geometry.n5_adducts()["adduct_families"]),
    ("C24", "Table 3", "median bend, oxidized by title (deg)",
     4.02, 0.005, lambda: _bend("oxidized", "title")),
    ("C25", "Table 3", "median bend, semiquinone (deg)",
     5.41, 0.005, lambda: _bend("semiquinone", "either")),
    ("C26", "Table 3", "median bend, reduced by identifier (deg)",
     13.50, 0.005, lambda: _bend("reduced", "identifier")),
    ("C27", "Table 3", "median bend, reduced by title (deg)",
     3.63, 0.005, lambda: _bend("reduced", "title")),
    ("C28", "Results 5", "structures measured",
     448, 0, lambda: int(geometry.deposited_bend().shape[0])),
    ("C29", "Results 5", "naive oxidized-against-reduced p-value",
     3.6e-11, 1e-12, lambda: geometry.naive_state_contrast()["p"]),
    ("C30", "Results 5", "title-labelled mean difference (deg)",
     1.14, 0.01, lambda: geometry.title_group_contrast()["mean_difference"]),
    ("C31", "Results 5", "its bootstrap lower bound (deg)",
     -0.20, 0.10, lambda: geometry.title_group_contrast()["ci_lo"]),
    ("C32", "Results 5", "its bootstrap upper bound (deg)",
     2.52, 0.10, lambda: geometry.title_group_contrast()["ci_hi"]),
    ("C33", "Results 5", "title-labelled Mann-Whitney p",
     0.66, 0.01, lambda: geometry.title_group_contrast()["p"]),
    ("C34", "Results 5", "reduced-identifier entries within 0.5 deg of the reference (%)",
     6, 0.5, lambda: geometry.restraint_check()["within_half_degree_pct"]),
    ("C35", "Results 5", "largest bend measured across the corpus (deg)",
     31.1, 0.05, lambda: geometry.restraint_check()["corpus_max"]),
    ("C38a", "Results 6", "all 92 targets bending further, sign test p",
     3e-19, 1e-19, lambda: cofolding.paired_response()["sign_p"]),
    ("C38b", "Results 6", "median predicted bend, oxidized arm, all 92 (deg)",
     2.85, 0.01, lambda: cofolding.paired_response()["median_oxidized"]),
    ("C38c", "Results 6", "median predicted bend, reduced arm, all 92 (deg)",
     4.24, 0.01, lambda: cofolding.paired_response()["median_reduced"]),
    ("C38d", "Results 6", "median shift, all 92 (deg)",
     1.49, 0.01, lambda: cofolding.paired_response()["median_shift"]),
    ("C38e", "Results 6", "median shift over run-to-run noise, all 92 (roughly seven)",
     7, 0.5, lambda: cofolding.paired_response()["shift_over_noise"]),
    ("C38f", "Methods", "targets eligible for the second run",
     56, 0, lambda: cofolding.second_run_selection()["eligible"]),
    ("C38g", "Methods", "eligible targets left out of the second run",
     0, 0, lambda: cofolding.second_run_selection()["left_out"]),
    ("C39", "Results 7", "targets responding in the correct direction, all 92",
     86, 0, lambda: cofolding.exposure_tests()["overall_correct"]),
    ("C40", "Table 4", "exposed families, correct direction",
     26, 0, lambda: _strat(True, "correct_direction")),
    ("C41", "Table 4", "exposed families, median shift (deg)",
     4.02, 0.01, lambda: _strat(True, "median_shift")),
    ("C42", "Table 4", "unexposed families, correct direction",
     60, 0, lambda: _strat(False, "correct_direction")),
    ("C43", "Table 4", "unexposed families, median shift (deg)",
     1.19, 0.01, lambda: _strat(False, "median_shift")),
    ("C44", "Table 4", "direction against exposure, Fisher p",
     0.18, 0.005, lambda: cofolding.exposure_tests()["direction_p"]),
    ("C45", "Table 4", "magnitude against exposure, Mann-Whitney p",
     5.5e-7, 1e-8, lambda: cofolding.exposure_tests()["magnitude_p"]),
    ("C46", "Results 7", "reduced arm as % of the reduced reference, exposed",
     86, 0.5, lambda: _strat(True, "reduced_arm_pct_of_reference")),
    ("C47", "Results 7", "the same, unexposed families (%)",
     27, 0.5, lambda: _strat(False, "reduced_arm_pct_of_reference")),
    ("C46b", "Results 7", "shift as % of the implied change, exposed families",
     29.5, 0.1, lambda: _strat(True, "shift_pct_of_implied")),
    ("C47b", "Results 7", "the same, unexposed families (%)",
     8.7, 0.1, lambda: _strat(False, "shift_pct_of_implied")),
    ("C46c", "Results 7", "median oxidized arm, exposed families (deg)",
     6.82, 0.01, lambda: _strat(True, "median_oxidized_bend")),
    ("C47c", "Results 7", "median oxidized arm, unexposed families (deg)",
     2.46, 0.01, lambda: _strat(False, "median_oxidized_bend")),
    ("C48", "Results 7", "unexposed response, sign test p",
     3e-12, 1e-12, lambda: cofolding.exposure_tests()["unexposed_sign_p"]),
    ("C49", "Results 7", "dose within exposed families, Spearman rho",
     -0.24, 0.01, lambda: cofolding.exposure_dose()["rho"]),
    ("C50", "Results 7", "its p-value",
     0.23, 0.005, lambda: cofolding.exposure_dose()["p"]),
    ("C51", "Results 6", "targets prepared for the ablation",
     312, 0, lambda: cofolding.completion_bias()["prepared"]),
    ("C34b", "Results 3", "entries carrying a state-specific identifier",
     215, 0, lambda: annotation.identifier_purity()["with_identifier"]),
    ("C34c", "Results 3", "of those, entries whose identifier and title disagree",
     4, 0, lambda: annotation.identifier_purity()["conflicts"]),
    ("C28b", "Table 3", "rows sum to fewer than the 448 measured",
     440, 0, lambda: int(geometry.bend_by_label_source().n.sum())),
    ("C57z", "Methods", "in-window title-only labels, all oxidized",
     111, 0, lambda: _confound("title only", "oxidized")),
    ("C57y", "Methods", "in-window reduced labels the identifier could have supplied",
     67, 0, lambda: _confound("identifier only", "reduced") + _confound("both", "reduced")),
    ("C50a", "Results 7", "median deposited bend, exposed families (deg)",
     21.07, 0.01, lambda: cofolding.deposited_bend_confound()["median_bend_exposed"]),
    ("C50b", "Results 7", "median deposited bend, unexposed families (deg)",
     3.97, 0.01, lambda: cofolding.deposited_bend_confound()["median_bend_unexposed"]),
    ("C50c", "Results 7", "shift against the target's deposited bend, Spearman",
     0.63, 0.01, lambda: cofolding.deposited_bend_confound()["rho_shift_vs_bend"]),
    ("C50d", "Results 7", "exposure-magnitude association, unadjusted",
     0.53, 0.01, lambda: cofolding.deposited_bend_confound()["rho_unadjusted"]),
    ("C50e", "Results 7", "the same, adjusted for deposited bend",
     0.33, 0.01, lambda: cofolding.deposited_bend_confound()["rho_adjusted"]),
    ("C50f", "Methods", "Hodges-Lehmann shift, exposed minus unexposed (deg)",
     2.72, 0.02, lambda: cofolding.location_shift()["pooled"][0]),
    ("T1r", "Abstract", "nicotinamide recorded how many times as often as flavin",
     7.2, 0.3, lambda: (lambda t: float(t.loc[t.cofactor == "nicotinamide", "pct"].iloc[0]
                                        / t.loc[t.cofactor == "flavin", "pct"].iloc[0]))(
         corpus.cofactor_classes_snapshot())),
    ("C50g", "Results 7", "upper bend stratum, median shift, exposed (deg)",
     5.47, 0.01, lambda: _strat_bend("above", "median_exposed")),
    ("C50h", "Results 7", "upper bend stratum, exposure contrast p",
     0.0001, 0.00005, lambda: _strat_bend("above", "p")),
    ("C50i", "Results 7", "lower bend stratum, exposure contrast p",
     0.13, 0.005, lambda: _strat_bend("at or below", "p")),
    ("M1", "Methods", "annotated entries excluded as time-resolved",
     57, 0, lambda: corpus.time_resolved_exclusion()["annotated_excluded"]),
    ("M2", "Methods", "that as a percentage of the annotated set",
     9.9, 0.05, lambda: corpus.time_resolved_exclusion()["annotated_pct"]),
    ("C34d", "Results 3", "identifier and title agree",
     211, 0, lambda: (annotation.identifier_purity()["with_identifier"]
                      - annotation.identifier_purity()["conflicts"])),
    ("C33a0", "Results 5", "measured entries whose only label is a title",
     284, 0, lambda: geometry.title_specificity()["n_total"]),
    ("C33a", "Results 5", "title-only entries whose title names another reducible species",
     96, 0, lambda: geometry.title_specificity()["n_ambiguous"]),
    ("C33b", "Results 5", "unambiguous-title contrast, reduced median (deg)",
     5.08, 0.01, lambda: geometry.title_specificity()["unambiguous_reduced"]),
    ("C33b2", "Results 5", "reduced titles naming another reducible species, median (deg)",
     1.84, 0.01, lambda: geometry.title_specificity()["ambiguous_reduced"]),
    ("C33c", "Results 5", "unambiguous-title contrast, difference (deg)",
     0.71, 0.01, lambda: geometry.title_specificity()["unambiguous_difference"]),
    ("C63a", "Results 8", "window labels that may not be about the flavin",
     58, 0, lambda: window.title_specificity()["n_ambiguous"]),
    ("C63b", "Results 8", "unambiguous-label gap",
     0.148, 0.005, lambda: window.title_specificity()["unambiguous_gap"]),
    ("C63c", "Results 8", "its permutation p",
     0.086, 0.005, lambda: window.title_specificity()["unambiguous_p"]),
    ("C63d", "Results 8", "ambiguous out-of-window labels, AUC on their own",
     0.271, 0.005, lambda: window.ambiguous_label_split()["auc_out"]),
    ("C63e", "Results 8", "out-of-window AUC with those excluded",
     0.456, 0.005, lambda: window.title_specificity()["unambiguous_auc_out"]),
    ("C33a2", "Results 5", "reduced-only titles naming another reducible species",
     67, 0, lambda: annotation.misencoding_specificity()["n_ambiguous"]),
    ("C17b", "Results 3", "misencoded share, unambiguous titles only (%)",
     55, 0.5, lambda: annotation.misencoding_specificity()["unambiguous_pct"]),
    ("C39b", "Results 7", "families the 92 targets fall into",
     40, 0, lambda: cofolding.cluster_level_response()["n_clusters"]),
    ("C39c", "Results 7", "families responding in the correct direction",
     38, 0, lambda: cofolding.cluster_level_response()["correct_direction"]),
    ("C45b", "Results 7", "exposure contrast at family level, p",
     0.0012, 0.0002, lambda: cofolding.cluster_level_response()["exposure_p"]),
    ("C39d", "Results 7", "FAE control, median shift (deg)",
     -0.04, 0.01, lambda: cofolding.fae_control()["median_fae_shift"]),
    ("C39e", "Results 7", "FAE control, targets moving upward",
     12, 0, lambda: cofolding.fae_control()["fae_positive"]),
    ("C39f", "Results 7", "FAE shift against zero, Wilcoxon p",
     0.60, 0.01, lambda: cofolding.fae_control()["fae_vs_zero_p"]),
    ("C39g", "Results 7", "no-pocket control, median shift (deg)",
     2.11, 0.01, lambda: cofolding.no_pocket_control()["median_shift"]),
    ("C39h", "Results 7", "no-pocket control, targets bending further",
     8, 0, lambda: cofolding.no_pocket_control()["positive"]),
    ("C57", "Results 8", "unprompted predictions scored",
     271, 0, lambda: window.window_auc()["n"]),
    ("C58", "Results 8", "AUC within the training window",
     0.674, 0.001, lambda: window.window_auc()["auc_in"]),
    ("C59", "Results 8", "n within the training window",
     178, 0, lambda: window.window_auc()["n_in"]),
    ("C60", "Results 8", "AUC outside the training window",
     0.391, 0.001, lambda: window.window_auc()["auc_out"]),
    ("C61", "Results 8", "n outside the training window",
     93, 0, lambda: window.window_auc()["n_out"]),
    ("C62", "Results 8", "the in-minus-out gap",
     0.283, 0.001, lambda: window.window_gap()["gap"]),
    ("C63", "Results 8", "its permutation p-value",
     1.1e-4, 5e-5, lambda: window.window_gap()["p"]),
    ("C64", "Results 8", "out-of-window AUC against chance, p",
     0.10, 0.01, lambda: window.window_auc()["p_out"]),
    ("C65", "Results 8", "out-of-window interval, lower bound",
     0.28, 0.01, lambda: window.window_auc()["ci_out"][0]),
    ("C66", "Results 8", "out-of-window interval, upper bound",
     0.51, 0.01, lambda: window.window_auc()["ci_out"][1]),
    ("C67a", "Limitation 5", "exposed targets whose own pre-cutoff entry is FDA-coded",
     19, 0, lambda: cofolding.self_exposure()["n_self_exposed"]),
    ("C67b", "Limitation 5", "exposed targets in total",
     26, 0, lambda: cofolding.self_exposure()["n_exposed"]),
    ("C67c", "Limitation 5", "median deposited bend, self-exposed targets (deg)",
     22.85, 0.01, lambda: cofolding.self_exposure()["median_bend_self_exposed"]),
    ("C67d", "Limitation 5", "median deposited bend, the rest (deg)",
     3.96, 0.01, lambda: cofolding.self_exposure()["median_bend_not_self_exposed"]),
    ("C67e", "Limitation 5", "deposited-bend imbalance by self-exposure, p",
     2.0e-7, 5e-8, lambda: cofolding.self_exposure()["bend_balance_p"]),
    ("C67f", "Limitation 5", "self-exposure association, adjusted for deposited bend",
     0.372, 0.005, lambda: cofolding.self_exposure()["rho_adjusted"]),
    ("C67g", "Limitation 5", "its p-value",
     0.0003, 0.0001, lambda: cofolding.self_exposure()["adjusted_p"]),
    ("C68a", "Results 8", "out-of-window entries in a 95% cluster holding a pre-cutoff entry",
     73, 0, lambda: window.novelty_split()["seen95"]),
    ("C68b", "Results 8", "the same share (%)",
     78, 0.5, lambda: window.novelty_split()["pct_seen95"]),
    ("C68c", "Results 8", "out-of-window entries seen at 30% identity",
     87, 0, lambda: window.novelty_split()["seen30"]),
    ("C68d", "Results 8", "the same share (%)",
     94, 0.5, lambda: window.novelty_split()["pct_seen30"]),
    ("C68e", "Results 8", "out-of-window entries novel at 30% identity",
     6, 0, lambda: window.novelty_split()["novel30"]),
    ("C68f", "Results 8", "AUC where the protein was seen at 95% identity",
     0.336, 0.005, lambda: window.novelty_split()["auc_seen"]),
    ("C68g", "Results 8", "its p-value",
     0.03, 0.005, lambda: window.novelty_split()["p_seen"]),
    ("C68h", "Results 8", "AUC where the protein is novel at 95% identity",
     0.583, 0.005, lambda: window.novelty_split()["auc_novel"]),
    ("C68i", "Results 8", "its p-value",
     0.60, 0.01, lambda: window.novelty_split()["p_novel"]),
    ("C68j", "Results 8", "entries whose protein is novel at 95% identity",
     20, 0, lambda: window.novelty_split()["n_novel"]),
    ("C69a", "Discussion", "oxidized arm, self-exposed against the rest (fold)",
     4.28, 0.02, lambda: cofolding.multiplicative_response()["ox_arm_ratio"]),
    ("C69b", "Discussion", "reduced arm, the same fold",
     4.75, 0.02, lambda: cofolding.multiplicative_response()["red_arm_ratio"]),
    ("C69c", "Discussion", "median reduced/oxidized ratio, all 92",
     1.48, 0.01, lambda: cofolding.multiplicative_response()["median_ratio"]),
    ("C69d", "Discussion", "the ratio in exposed families",
     1.55, 0.01, lambda: cofolding.multiplicative_response()["ratio_exposed"]),
    ("C69e", "Discussion", "the ratio in unexposed families",
     1.45, 0.01, lambda: cofolding.multiplicative_response()["ratio_unexposed"]),
    ("C69f", "Discussion", "difference between those ratios, p",
     0.034, 0.005, lambda: cofolding.multiplicative_response()["ratio_exposure_p"]),
    ("C69g", "Discussion", "the response in unexposed families alone, p",
     8.4e-11, 5e-12, lambda: cofolding.multiplicative_response()["response_unexposed_p"]),
    ("C69h", "Discussion", "deposited bend against the shift in degrees, Spearman",
     0.630, 0.005, lambda: cofolding.multiplicative_response()["bend_vs_shift_rho"]),
    ("C69i", "Discussion", "deposited bend against the ratio, Spearman",
     0.129, 0.005, lambda: cofolding.multiplicative_response()["bend_vs_ratio_rho"]),
    ("C69j", "Discussion", "that correlation's p-value",
     0.22, 0.01, lambda: cofolding.multiplicative_response()["bend_vs_ratio_p"]),
    # Added in revision. SA and SB are Tables H and I of S1 Text (Text D); R and L are numbers quoted
    # in the response to Reviewer 1 and in the two limitations added for that reviewer.
    ("SA1", "Table H in S1 Text", "contact residues in common, identical sequence (%)",
     94, 0.5, lambda: 100 * _pocket("same sequence (100% identity)", "shared_contact_residues")),
    ("SA2", "Table H in S1 Text", "contact residues in common, same 95% cluster (%)",
     93, 0.5, lambda: 100 * _pocket("same 95%-identity cluster", "shared_contact_residues")),
    ("SA3", "Table H in S1 Text", "contact residues in common, same 30% family, other protein (%)",
     65, 0.5, lambda: 100 * _pocket("same 30%-identity family, different 95% cluster",
                                    "shared_contact_residues")),
    ("SA4", "Table H in S1 Text", "contact residues in common, different 30% families (%)",
     26, 0.5, lambda: 100 * _pocket("different 30%-identity families",
                                    "shared_contact_residues")),
    ("SA5", "Table H in S1 Text", "groups, identical sequence",
     103, 0, lambda: _pocket("same sequence (100% identity)", "groups")),
    ("SA6", "Table H in S1 Text", "groups, same 95% cluster",
     83, 0, lambda: _pocket("same 95%-identity cluster", "groups")),
    ("SA7", "Table H in S1 Text", "groups, same 30% family, other protein",
     17, 0, lambda: _pocket("same 30%-identity family, different 95% cluster", "groups")),
    ("SA8", "Table H in S1 Text", "groups, different 30% families",
     65, 0, lambda: _pocket("different 30%-identity families", "groups")),
    ("SA9", "Table H in S1 Text", "measured structures holding one flavin type",
     424, 0, lambda: surroundings.structures_measured()["one_flavin_type"]),
    ("R4a", "Response, surroundings", "bend implied by the two reference geometries (deg)",
     13.6, 0.05, lambda: IDEAL_BEND - FAD_REFERENCE),
    ("R4b", "Response, surroundings",
     "same-protein difference under the reduced identifier, as a multiple of that under FAD or FMN",
     2.5, 0.05, lambda: (_paired("reduced by identifier", "median_difference")
                         / _paired("reduced by title", "median_difference"))),
    ("R7a", "Response, restraints", "measured entries under a state-agnostic identifier",
     284, 0, lambda: geometry.agnostic_identifier_bend()["n"]),
    ("R7b", "Response, restraints", "of those, bent by more than 10 degrees",
     43, 0, lambda: geometry.agnostic_identifier_bend()["bent_beyond_threshold"]),
    ("R7c", "Response, restraints", "that as a percentage",
     15, 0.5, lambda: geometry.agnostic_identifier_bend()["bent_beyond_threshold_pct"]),
    ("R7d", "Response, restraints", "their median bend at 2.0 A or better (deg)",
     5.2, 0.05, lambda: geometry.agnostic_identifier_bend()["median_at_or_below_cut"]),
    ("R7e", "Response, restraints", "their median bend at lower resolution (deg)",
     1.1, 0.05, lambda: geometry.agnostic_identifier_bend()["median_above_cut"]),
    ("R7f", "Response, restraints", "of those entries, solved at 2.0 A or better",
     174, 0, lambda: geometry.agnostic_identifier_bend()["n_at_or_below_cut"]),
    ("R7g", "Response, restraints", "of those entries, solved at lower resolution",
     110, 0, lambda: geometry.agnostic_identifier_bend()["n_above_cut"]),
    ("R8a", "Response, resolution", "flavin entries solved at 2.0 A or better",
     2365, 0, lambda: corpus.resolution_coverage()["at_or_below_cut"]),
    ("R8b", "Response, resolution", "that as a percentage of the corpus",
     44, 0.5, lambda: corpus.resolution_coverage()["at_or_below_cut_pct"]),
    ("R8c", "Response, resolution", "median resolution of the corpus (A)",
     2.1, 0.005, lambda: corpus.resolution_coverage()["median"]),
    ("R8d", "Response, resolution", "measured structures solved at 2.0 A or better",
     263, 0, lambda: corpus.resolution_coverage()["measured_at_or_below_cut"]),
    ("R8e", "Response, resolution", "that as a percentage of the measured structures",
     59, 0.5, lambda: corpus.resolution_coverage()["measured_at_or_below_cut_pct"]),
    ("R8f", "Response, resolution", "same-protein difference, both at or below 1.8 A (deg)",
     4.7, 0.05, lambda: _paired_at(1.8, "at or below")),
    ("R8g", "Response, resolution", "same-protein difference, both above 1.8 A (deg)",
     0.0, 0.05, lambda: _paired_at(1.8, "above")),
    ("R8h", "Response, resolution", "same-protein difference, both at or below 2.2 A (deg)",
     3.7, 0.05, lambda: _paired_at(2.2, "at or below")),
    ("R8i", "Response, resolution", "same-protein difference, both above 2.2 A (deg)",
     0.0, 0.05, lambda: _paired_at(2.2, "above")),
    ("R8j", "Response, resolution", "proteins compared at or below 1.8 A",
     19, 0, lambda: _paired_at(1.8, "at or below", "proteins")),
    ("R8k", "Response, resolution", "of those, reduced flavin more bent",
     16, 0, lambda: _paired_at(1.8, "at or below", "positive")),
    ("R8l", "Response, resolution", "proteins compared at or below 2.2 A",
     36, 0, lambda: _paired_at(2.2, "at or below", "proteins")),
    ("R8m", "Response, resolution", "of those, reduced flavin more bent",
     29, 0, lambda: _paired_at(2.2, "at or below", "positive")),
    ("L8a", "Methods", "entries labelled with two states at once",
     29, 0, lambda: corpus.coverage()["multi_state"]),
    ("L8b", "Methods", "corpus entries removed as time-resolved or trapped",
     138, 0, lambda: corpus.time_resolved_exclusion()["corpus_excluded"]),
    ("L8c", "Methods", "entries carrying a label (%)",
     10.7, 0.05, lambda: corpus.coverage()["annotated_pct"]),
]

# Table I in S1 Text, one row per contrast: proteins, reduced more bent, median difference, its interval
# and the Wilcoxon p-value, each with the tolerance its rounding in the table allows.
_SAME_PROTEIN = [
    ("reduced by title", 55, 37, 2.3, 0.1, 4.0, 5e-5, 1e-5),
    ("reduced by title, title names no other reducible species", 33, 23, 2.3, 0.0, 3.6,
     8e-4, 1e-4),
    ("reduced by title, both at or below 2.0 A", 32, 27, 3.8, 2.4, 5.2, 2e-5, 5e-6),
    ("reduced by title, both above 2.0 A", 18, 10, 0.0, -0.1, 1.0, 0.39, 0.005),
    ("reduced by identifier", 12, 10, 5.8, 3.1, 12.7, 0.002, 0.0005),
    ("control: one state, random halves", 34, 19, 0.1, -0.3, 1.6, 0.45, 0.005),
    ("reduced by title, time-resolved entries left out", 52, 35, 2.2, 0.1, 3.6, 7e-5, 1e-5),
]
for _row, (_name, _n, _up, _median, _lo, _hi, _p, _p_tol) in enumerate(_SAME_PROTEIN, 1):
    for _letter, _column, _value, _tol in (
            ("a", "proteins", _n, 0), ("b", "positive", _up, 0),
            ("c", "median_difference", _median, 0.05), ("d", "ci_lo", _lo, 0.05),
            ("e", "ci_hi", _hi, 0.05), ("f", "wilcoxon_p", _p, _p_tol)):
        CLAIMS.append((f"SB{_row}{_letter}", "Table I in S1 Text", f"{_name}: {_column.replace('_', ' ')}",
                       _value, _tol, lambda n=_name, c=_column: _paired(n, c)))


@lru_cache(maxsize=None)
def _surroundings_table(name):
    """One of the surroundings tables, computed once per run."""
    return getattr(surroundings, name)()


@lru_cache(maxsize=None)
def _same_protein_at(cut):
    """The same-protein contrast table with the resolution split moved to another cut."""
    return surroundings.same_protein_contrast(cut=cut)


def _paired_at(cut, side, column="median_difference"):
    """One cell of the same-protein contrast on one side of a resolution cut."""
    table = _same_protein_at(cut)
    row = table[table.contrast == f"reduced by title, both {side} {cut} A"]
    return float(row[column].iloc[0])


def _pocket(grouping, column):
    """One cell of the contact-residue table."""
    table = _surroundings_table("pocket_similarity")
    return float(table[table.grouping == grouping][column].iloc[0])


def _paired(contrast, column):
    """One cell of the same-protein contrast table."""
    table = _surroundings_table("same_protein_contrast")
    return float(table[table.contrast == contrast][column].iloc[0])


def _strat_bend(stratum, field):
    """One cell of the bend-stratified exposure table."""
    t = cofolding.bend_stratified_exposure()
    return float(t.loc[t.stratum == stratum, field].iloc[0])

def _confound(source, state):
    """One cell of the in-window label-source table."""
    import numpy as np
    from .paths import corpus
    from .window import labelled
    d = labelled().merge(corpus()[["pdb_id", "has_code_signal", "has_title_signal"]], on="pdb_id")
    d = d[d.in_window]
    src = np.where(d.has_code_signal & ~d.has_title_signal, "identifier only",
          np.where(d.has_title_signal & ~d.has_code_signal, "title only", "both"))
    return int(((src == source) & (d.state.values == state)).sum())

def _wording(key):
    """Unannotated share for one row of the word-list sensitivity table."""
    table = annotation.wording_sensitivity()
    row = table[table.word_list.str.contains(key)]
    return float(row.unannotated_pct.iloc[0])


def _bend(state, source):
    """One cell of the deposited-bend table."""
    table = geometry.bend_by_label_source()
    row = table[(table.state == state) & (table.label_source == source)]
    return float(row.median_bend.iloc[0])


def _strat(exposed, column):
    """One cell of the exposure stratification table."""
    table = cofolding.exposure_stratification()
    return float(table[table.family_exposed == exposed][column].iloc[0])


def check_all():
    """Recompute every scalar claim and compare it against the published value."""
    results = []
    for claim_id, where, what, published, tolerance, compute in CLAIMS:
        try:
            got = float(compute())
            ok = abs(got - published) <= tolerance
            error = None
        except ImportError:
            raise                        # a missing dependency is not a failed claim
        except Exception as exc:
            got, ok, error = float("nan"), False, f"{type(exc).__name__}: {exc}"
        results.append(dict(id=claim_id, section=where, claim=what, published=published,
                            recomputed=got, agrees=ok, error=error))
    return results
