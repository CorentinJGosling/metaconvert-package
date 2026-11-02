# Revue statistique avant push, 2026-11-02

Arbre revu : `master` 7b35d10 / `dev/2.1.0` 5f36c9a, `R/` identique au tag `eval-set2` (vérifié avant
et après la revue : rien n'a été modifié sous `R/`). Revue en deux vagues :

- code ajouté depuis le dernier audit (35a9727..HEAD, ~3 700 lignes) : routes paired d/g, dispersions
  mixtes, E10/E11/E12, F4, V63-V66 ;
- code ancien relu contre la littérature de `data-raw/` (pré-post/ANCOVA, binaire, conversions r<->d,
  fiabilité/médianes/proportions) ;
- un balayage numérique en boîte noire (~2 400 contrôles contre les premiers principes et metafor 5.0.1).

Chaque constat ci-dessous a un script de reproduction. Les scripts sont dans le scratchpad de la session
(`C:/Users/coren/AppData/Local/Temp/claude/c--Users-coren-Documents-sideprojet-metaConvert/950bb45c-ebec-4d0c-a111-0418c2df67c1/scratchpad/`,
dossiers `agents/<tranche>/` et `me/`). Les constats marqués (R) ont été rejoués à la main par la
session principale.

## Verdict

Aucune erreur dans les formules centrales sur des entrées ordinaires : SMD, pré/post (bit-exact avec
SMCC/SMCR/SMCRH/SMCRPH sous `hedges_olkin`), ANCOVA (Cooper 12.24/12.26), 2x2/OR/RR/RD/IRR, OR<->RR
(Zhang & Yu, reconstruction de tables, Di Pietrantonj, metaumbrella), OR -> r (Bonett, Digby),
corrélations, fiabilité, SEM, proportions, régression, lnVR/lnCVR, `aggregate_df()`.

En revanche : des SE fausses dans les conversions à risque de base fixé, une SE de Mathur trop grande,
une saisie utilisateur d'une autre mesure versée telle quelle dans le pool, trois bugs de recyclage
qui donnent de faux nombres en appel direct, et une douzaine de fausses alertes dans les drapeaux
récents.

## A. Estimations ou SE fausses dans `convert_df()` + `summary()`

| id | où | quoi | ampleur |
|---|---|---|---|
| BIN-1 (R) | `es_from_stand_RD.R:125, 143-145`; `es_from_stand_OR.R:592-593`; `es_from_stand_RR.R:233` | Conversions RD->OR/RR, OR->RD/NNT, RR->RD : la variance complète de l'entrée passe par une dérivée prise à p0 fixé. Exact seulement si p0(1-p0) = p1(1-p1). | 50/100 vs 2/100 : SE logOR 0.208 au lieu de 0.742 (Woolf), x0.28. OR->RD x0.28-0.64 à p1 = .02 ; RR->RD jusqu'à x13. Hypothèse documentée seulement sur `?es_from_rd_se`. Avec les effectifs des bras, la règle de `.rr_from_or_se()` (rapport des SE marginales de la table) donne la bonne valeur. |
| CS1 / CS2 (R) | `internal_multiple_formulas.R:2351-2357` (`.mathur_smd_se`), appels 2414-2417, 2462-2467 | SE de Mathur & VanderWeele : la formule publiée traite r et s_x comme indépendants ; or d = delta * b / s_e. Variance correcte : (delta/s_x)^2/(N-3) + d^2/(2(N-2)). Avec `unit_type = "sd"` le terme en s_x ne devrait pas exister. | Monte Carlo 20 000 réplicats : SE x1.04 / 1.20 / 1.53 à rho = .3 / .6 / .9, identique à N = 45 et 400 ; `sd` : x1.09 / 1.19 à .6 / .9. Conservateur (sous-pondère), fidèle à l'article. |
| ME-1 (R) | `es_from_USER.R` ~935-965 (`passthrough_idx <- which(!has_known_type ...)`) | Une valeur typée explicitement `prop`, `alpha`, `omega` ou `icc` dans `user_es_original_measure_crude` est versée sans conversion sous `measure` = r, z, d, md, rd, nnt. Seuls les rapports (or/rr/irr/hr) sont refusés. Le Rd le dit (« passed through unchanged, with a warning »), la Note du même Rd dit l'inverse. | Proportion 0.88 -> r = 0.88, SE 0.033, aucun drapeau sous r et rd. L'avertissement (« No conversion applied ») laisse croire que la ligne est écartée. Correction naturelle : passthrough seulement si le type est vide ou égal à la cible. Script `me/01_user_passthrough.R`. |
| BIN-2 (R) | `es_from_PHI_CHISQ.R:57-60` | phi / chi-deux sans marges -> d via `es_from_pearson_r()` en `viechtbauer`, qui lit phi comme une bisériale. | Table 30/20 vs 20/30 : d = 0.3225, contre 0.4082 (Wilson 2001 éq. 14) et 0.4471 pour la même table saisie avec ses marges (x0.72). |
| BIN-3 (R) | `es_from_PHI_CHISQ.R:359` | `yates_chisq = TRUE` ignoré sans marges : phi = sqrt(chi2/N) sur un chi-deux corrigé. | r -20 % à N = 20, -12.5 % à 40, -3.3 % à 200. |
| RM-2 | `es_from_ANOVA_med_range_quart.R:46-49, 63-66` | Constante de l'IQR lue à `ceiling((n-1)/4)` (point ouvert du 2026-09-13), quantifiée : la table sous-estime toujours la SD hors de n = 4Q+1. | SD -7 % à n = 6, -2.8 % à n = 10, -1.5 % à 14 ; la forme fermée 2*qnorm((0.75n-0.125)/(n+0.25)) reste sous +1 % dès n = 6. d +2.9 % à 10 par bras. `meta` a la même règle. |
| CS6 | `es_from_spearman_COR.R:47-50, 153-160` | Spearman sous `cor_to_smd = "mathur"` garde la variance de Pearson ; le Rd dit à tort que la variance de Mathur n'a pas de terme en SE(r). | SE 4.5-10.5 % trop petite à r_s = 0-0.7 (à combiner avec CS1). |
| CS-F1 | tétrachorique, `es_from_2x2` | Table avec une cellule vide : la SE de la bisériale tétrachorique est du bruit numérique (Hessienne singulière) et le pipeline la sélectionne. | `df.haza` ligne 51 sous `measure = "r"` : es = -1, se = 23 726 ; NA en appel direct (la cellule stockée diffère de 2e-15). Poids négligeable, sortie non reproductible. Proposition : garder r, SE = NA. |
| ME-2 (R) | RR->OR `metaumbrella` (n_cases / n_controls) | RR non corrigé d'une table à cellule non-événement nulle (RR fini) : l'énumération renvoie l'OR d'une table inexistante. | 10/0 vs 5/15 : OR 38.5 (SE 1.02) contre 59.2 (SE 1.53) corrigé. Avec le RR corrigé : exact. Rare. Le `round()` manquant ligne 1137 n'en est pas la cause. |

## B. Faux nombres en appel direct seulement (`convert_df()` non touché ; metaumbrella l'est)

| id | où | quoi |
|---|---|---|
| PA-F1 (R) | `es_from_PAIRED_STATISTICS.R:91-93, 136` | `es_from_paired_t()` ne recycle pas `r_pre_post_*` ; t et n scalaires + r vecteur -> g et IC de g de la ligne 1 sur toutes les lignes (0.366 au lieu de 0.366 / 0.289 / 0.129). Hérité par `_pval`, `paired_f`, `paired_f_pval`. Un r de longueur 2 sur 3 lignes est recyclé sans erreur (la version single-group refuse). |
| PA-F2 (R) | `es_from_ANCOVA_means.R:121` | `es_from_ancova_means_sd/_se/_ci` : `ancova_mean_exp` scalaire + `ancova_mean_nexp` vecteur -> md et IC de md de la ligne 1 (3, 3, 3 au lieu de 3, 4, 1.5) ; d correct, donc md et d se contredisent. |
| CS3 (R) | `es_from_stand_COR.R:177`, `es_from_spearman_COR.R:114` | `ifelse(is.na(n_sample), n_exp + n_nexp, n_sample)` à test de longueur 1 : r scalaire + effectifs vecteurs -> n de la ligne 1. r_se 0.137 x3 au lieu de 0.137 / 0.146 / 0.0645 ; d_se ligne 3 0.242 au lieu de 0.112. `pearson_r`, `fisher_z`, `spearman_rho`. Absents du balayage de recyclage du 2026-10-07. |
| RM-3 | `es_from_ICC.R:316-322` | ICC < -1/(k-1) accepté en `bonett` et `raw` (V41 n'agit que dans `convert_df()`) : icc = -0.8, k = 3 -> 18.8 fois le poids d'un icc de 0.8. |
| RM-4 | `es_from_PROP.R:100-137` | `n_sample = 0` corrigé en ligne poolable (raw 0.5, se 0.5) ; n négatif -> NaN. |
| RM-1 (R) | `es_disattenuate.R:148-156` | IC du r corrigé via la SE delta sur z : couverture 0.97 / 0.91 / 0.86 à r_c = .375 / .857 / .923, 19-29 % de lignes NA. La correction des bornes de l'IC de r observé (Hunter & Schmidt, la source citée) couvre 0.949-0.955 partout et n'est jamais NA. Fonction autonome. |

## C. Drapeaux : fausses alertes ou messages erronés (code récent, aucune estimation ne bouge)

| id | où | quoi |
|---|---|---|
| NF-1 | `internal_flags.R:6175` | Plafond F2 dw/gw 2.5 sqrt(1/n + d^2/2n) bâti sur la variance de d_z ; avec le standardiseur par défaut (`bonett`), variance (1 + k^2 - 2rk)/n + ... : fausse alerte dès k = s_post/s_pre > 2.7 (r = .2) à 3.3 (r = .8). Régression : l'ancien plafond était muet. |
| NF-2 | `internal_flags.R:6478` (E10) | Moyennes+SD contre 2x2 répondeurs du même critère : rapport des SE 2.2-2.8 par perte d'efficacité de la dichotomisation, signalé [DISCORDANT]. F2 exempte déjà les d d'origine binaire. |
| NF-3 | idem | RD dérivé d'un OR (SE delta à p0 fixé, cf. BIN-1) contre la table : rapport 3.6, alors que le commentaire d'E10 affirme que ce cas reste sous 2. |
| NF-4 | idem | md Welch (means_sd) contre md poolée (IC Student) : rapport -> s1/s2 quand n2/n1 grandit ; 2.15 à n 30/500, SD 2.5/1. |
| WR1 (R) | `internal_flags.R:7981` | E12 : `s_pad11` ne lit que `mean_pre_sd_exp` / `mean_sd_exp` ; une SD issue d'une SE ou d'un IC a un pad nul -> `[DISCORDANT] Change statistic not compatible` sur une ligne correcte (r = 0.95, SE imprimées à 1 décimale). |
| WR6 (R) | `internal_flags.R:6984` | Intervalle mdw lu sur 1.96 seulement (la branche own-data lit aussi t(n-1)) : ligne correcte à n = 6 avec IC sur t(5) -> `[UNUSUAL] Implied pre-post correlation 0.13, against 0.47` ; la note de pool annonce 0.47 pour un vrai 0.50 ; un pool « deux groupes indépendants » sur t(2n-2) reçoit quatre [DISCORDANT] au lieu du bon diagnostic. |
| WR3 | `internal_flags.R:8112` | Le contrôle du g raw-score n'a pas le 5e standardiseur (SD poolée, J(2n-2)) qu'E11 a reçu en B2 : g correct déclaré « not attainable » à n = 5-8. |
| WR5 | `internal_flags.R:8039, 8064` | Conseil E12 arrondi à 2 décimales et borné à +-1 : « r_pre_post_exp = 1.00 » ; le suivre fait perdre la ligne (es NA). |
| WR2 | `internal_within_change.R:221-223` | L'intervalle de r de la ligne ignore l'arrondi des deux SD (les bornes de cohérence l'intègrent) : 1-2 lignes correctes sur 1 500. |
| WR4 | `internal_flags.R:6889, 6946` | « pre-post correlation of NA » dans un [INFO] quand l'effet saisi vaut 0. |
| NF-6 | `internal_flags.R:822` | V10 n'inclut pas `sd_dv` / `sd_iv` : beta_unstd avec sd_dv = 0 perdu sans message. |
| NF-5 | `internal_flags.R:1340` | V40 lit `reported` avant V2/V3 : alpha brut = 1 avec IC [0.95, 0.98] -> « enters the pool at 1 » alors que la ligne est perdue. |
| NF-7 | `internal_flags.R:1081` | V66 non restreint à la mesure analysée. |

Suspicion (sans repro complète) : F4 met en cause l'entrée pour une SE produite par une conversion du
package (`rr_to_or = "transpose"`, RD->OR) ; sa liste de causes devrait nommer la conversion.

## D. Documentation et conventions à qualifier

- PD-1 : `paired_d_type = "raw_score"` regroupe SD de base, SD finale et d_rm ; avec des SD pré/post
  différentes (rapport 1.25-1.5) la SE vaut 0.73-0.85 de l'écart-type empirique (couverture .87-.90).
  Le Rd ne donne ni le sens ni l'ampleur.
- PD-2 : le défaut `smd_var = "borenstein"` sur un d_z calculé avec la SD du changement de l'échantillon
  (paired t, d/g change-score) : SE 0.68-0.71 / 0.89 / 0.95 de l'empirique à n = 5 / 10 / 20. La
  justification interne du défaut (CLAUDE.md, mesurée sur pré/post avec r connu) ne se transpose pas.
  Même convention que metafor.
- PA-F3 : `cov_outcome_r` décrit comme « le R de MSE = MSW(1 - R^2) » ; avec un R d'échantillon l'identité
  exacte porte (N-2)/(N-2-q) : d sous-estimé de sqrt((N-2-q)/(N-2)), 2.8 % à N = 20, q = 1.
- PA-F4 : variance de d_rm attribuée à la table 12.2 de Cooper, qui donne (1/n + d^2/2n)*2(1-r) ; la
  formule du package (Morris & DeShon 2002) est la bonne (Monte Carlo), l'attribution est fausse.
- CS4 : le r -> d par défaut lit r comme une bisériale (coupure de X au quantile n_exp/N) ; un
  point-bisérial saisi en `pearson_r` perd 21 % (20/20) à 40 % (5/40). Le Rd dit seulement « delta method ».
- CS5 : la justification du placement de `transf.rtod` dans g (commentaire 2476-2489) date de la forme
  sans bras (h = 4) ; sous la règle actuelle (N/2 par bras) c'est la case d qui est la moins biaisée.
- BIN-4 : l'option `grant` (Zhang & Yu) ne rappelle pas qu'un OR ajusté n'a pas de risque de base unique
  ni que les bornes converties à p0 fixé donnent un intervalle trop étroit (SE logRR 0.137 contre 0.170
  sur la table 2 de Grant).
- Variance Bonett poolée : coefficient de d^2 générique 1/(2N), alors que la branche d_av poolée prend la
  forme delta exacte ; Bonett 2008 utilise n_j - 1. Petit, mais incohérent. Commentaire périmé
  `internal_multiple_formulas.R:1947-1961`.
- Alpha : le biais ln(n/(n-1)) de Bonett (2010) / Bonett & Wright (2015) n'est pas retiré (comme metafor
  ABT) : pool à n = 30 de 0.794 pour 0.80 ; 0.0015 à n = 100. La SEM, elle, applique son terme de biais.
- Attributions : moyenne (a + 2m + b)/4 + (a - 2m + b)/(4n) = Hozo 2005 (Wan l'a abandonnée) ; « van Zyl »
  pour la SE brute d'alpha seulement sous symétrie composée ; « Bonett (2002) » pour ln(1 - ICC) ; la
  citation « Wen, Zhang & Yang 2005 » (`es_from_2x2.R:103`) semble être Wen, Badgett & Cornell 2005
  (`data-raw/NNT.pdf`).
- Remarques sans conséquence : `lipsey_cooper` sur a = N^2/(n1 n2) (Borenstein) ; J appliqué au d de
  Mathur ; `cohen_d_adj` etc. ; commentaire périmé `es_from_USER.R:318-320` ; `.estimate_n_from_irr()` et
  `.estimate_n_from_rr()` sans appelant ; incohérence de recyclage alpha/icc (erreur bruyante) ;
  `n_cov_ancova` manquant : q = 0 sur certaines routes, erreur sur d'autres.

## E. Vérifié et correct (résumé)

Routes paired d/g et leurs variances (SMCC/SMCR bit-exact) ; épissage des dispersions mixtes ;
`pool_arms()` split du g ; formules d'E11/E12 (r depuis les SD, statistiques -> SD du changement, bande de
Fisher, `.printed_dec`) ; planchers F4 (vraies bornes inférieures, Cauchy-Schwarz, y compris Peto/MH/+0.5) ;
V63/V64/V65/V66 ; minimum E2 sur l'échelle log ; annotation des médianes ; pré/post une et deux arms
(Morris 2008 Table 1 reproduite) ; 14 routes ANCOVA ; Zhang & Yu (Grant tables 1-2 reproduites) ;
`.solve_2x2_from_or` (3 000 tables sur 3 000) ; metaumbrella ; Di Pietrantonj ; IRR/IRD (= escalc) ; phi /
chi-deux avec marges ; OR -> r (Bonett & Price 2005 exemples reproduits ; Digby) ; RBIS/Soper ; z de
Jacobs & Viechtbauer ; Lipsey-Cooper ; g et variances (LS2 / LS) ; d -> log OR ; Wan S2/S3 ; proportions
(PR/PLO/PFT) ; alpha (Bonett, HW, raw = ARAW) ; ICC (Fisher, Spearman-Brown) ; SEM/SDC ; parts de
`reliability_heterogeneity()` (= MetaUtility) ; régression (= PCOR/ZPCOR) ; lnVR/lnCVR (Nakagawa 2015) ;
`aggregate_df()` (Borenstein ch. 23-24, GLS AR(1)) ; inversions de p-valeurs ; drapeaux reverse_* ;
`convert_df()` + `summary()` sur df.haza / df.short / df.psychom (1 846 / 1 848, les deux écarts = CS-F1).

## F. Ce qui changerait les sorties de `convert_df()` (donc l'évaluation du jeu no 2)

Changent des sorties du pipeline : BIN-1, BIN-2, BIN-3, CS1/CS2/CS6, ME-1, RM-2, CS-F1, et toutes les
corrections de la section C. Ne les changent pas : PA-F1, PA-F2, CS3, RM-3, RM-4, RM-1 et la documentation.

## G. Statut des corrections (2026-11-02, après « fixe tout ce qui est un bug clair »)

Corrigé, chaque correction avec un bloc de test qui échoue sur 5f36c9a et passe après
(`test-audit-2026-11-02-routes.R`, `-within.R`, `-flags.R`) :

- A : ME-1 (saisie typée dans une autre mesure), CS2 (terme en s_x de Mathur sous
  `unit_type = "sd"`, l'article dit de l'omettre), CS6 (variance de Spearman sous Mathur).
- B : PA-F1, PA-F2, CS3 (recyclage), RM-3 (plancher de l'ICC), RM-4 (n <= 0).
- C : NF-1, NF-2, NF-3, NF-4, NF-5, NF-6, NF-7, WR1 à WR6, et S3 (ligne mdw expliquée par
  ses propres données appelée « deux groupes indépendants »).
- D : PA-F4 (attribution de la variance de d_rm), CS4 (le r -> d par défaut lit une
  bisériale), citation Wen 2005 (inexistante, remplacée par Wen, Badgett & Cornell 2005),
  Hozo 2005 pour la moyenne de la route min/max ; PD-1 documenté par l'autre session.

Non corrigé, choix méthodologiques ou limites de la littérature, au mainteneur :
CS1 (formule publiée de Mathur, conservatrice), BIN-1, BIN-2, BIN-3, BIN-4, RM-1, RM-2,
CS-F1, CS5, ME-2, PA-F3, PD-2, biais d'alpha (Bonett 2010), NF-8 (nouveau : E10 entre une
route endpoint et une route de variation, rapport 2.2 à r = 0.9 sur données correctes).

Arbitrages introduits par les corrections : F2 ne voit plus seul une SE de base saisie comme
SD sur une ligne isolée (le contrôle des SE aberrantes du pool la nomme encore) ; sous rd,
E10 ne compare plus un RD issu d'un OR à la table.

Vérifications sur l'arbre final (les deux sessions comprises) : suite principale 11736
réussis, 0 échec (+142) ; suite archivée 7355, 0 échec ; simulations 1825, 0 échec. Les 41
agrégats ont été régénérés, sans incohérence de provenance : 39 sont identiques à l'octet,
02a et 02b ne bougent que sur les colonnes de SE de `mathur_2sd` (rapport SE médian 1.038 ->
1.022 et 1.038 -> 1.001, couverture plus proche de 0.95). R CMD check --as-cran 0/0/1 et
noSuggests 0/0/1 : la note restante est celle de `near_own` (lot 5), un renommage sans effet
qui périmerait neuf agrégats, laissé au mainteneur.
