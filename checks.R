## =============================================================================
## metaConvert -- toutes les verifications, depuis une console R.
##
##   setwd("c:/Users/coren/Documents/sideprojet/metaConvert")
##   source("checks.R")
##
##   check_all()                       # les trois suites            (~30 min)
##   check_archived()                  # juste tests_save/checked    (~25 min)
##   check_archived("test-flags.R")    # un seul fichier de tests_save
##   check_archived(verbose = TRUE)    # voir QUELS tests echouent
##   check_deps()                      # hygiene des dependances     (instantane)
##   check_cran()                      # R CMD check --as-cran       (~10 min)
##   check_nosuggests()                # la flavour qui a regresse deux fois
##   check_win("devel")                # win-builder  (envoi externe, reponse par mail)
##   check_revdeps()                   # depuis une session R PROPRE
##   check_before_cran()               # la sequence complete, du moins cher au plus cher
##
## LE PIEGE N°1 : sans NOT_CRAN="true", 12 fichiers / ~1585 assertions sont
## silencieusement sautes et la suite passe au vert en testant beaucoup moins.
## Chaque fonction ci-dessous le pose elle-meme.
## =============================================================================

.check_package_root <- function() {
  # source() exposes its file in a frame; sys.source() may not. Starting from
  # the working directory also supports tests and commands in nested folders.
  source_files <- vapply(rev(sys.frames()), function(frame) {
    f <- frame$ofile
    if (is.character(f) && length(f) == 1L) f else ""
  }, character(1))
  starts <- unique(c(getwd(), dirname(source_files[nzchar(source_files)])))
  for (start in starts) {
    path <- normalizePath(start, winslash = "/", mustWork = FALSE)
    repeat {
      description <- file.path(path, "DESCRIPTION")
      if (file.exists(description)) {
        d <- read.dcf(description)
        if ("Package" %in% colnames(d) && identical(unname(d[1, "Package"]), "metaConvert")) return(path)
      }
      parent <- dirname(path)
      if (identical(parent, path)) break
      path <- parent
    }
  }
  stop("Cannot locate the metaConvert checkout; source checks.R from its project directory.", call. = FALSE)
}

PKG_ROOT <- .check_package_root()

## References au 2026-09-23 (release v2.0.1). Mets-les a jour quand elles bougent
## POUR UNE RAISON QUE TU PEUX EXPLIQUER -- un total qui BAISSE sans echec signifie que
## des assertions ont cesse de s'executer, pas que tout va bien.
## Hausse expliquee : regressions du 12/09, integration archivee recursive,
## fixtures deterministes et controles MCSE/provenance/interpretation des simulations.
## main 7272 -> 7403 : test-audit-2026-09-19-fixes.R (+131) ; 7403 -> 7582 :
## test-audit-2026-09-23-fixes.R (+177) et deux controles pipeline ajoutes au test du
## 19/09 (+2). archived 7314 -> 7318 : test-guidance.R, logvr sans route SMD (+2), et
## test-PHI-CHISQ.R, reverse_chisq reconstruit la table negative (+2).
## 2026-09-28. main 7582 -> 7971 : +192 entre le 23/09 et le 27/09 (dont
## test-sem-measure.R 113, test-V54 30, test-V55 21), +72 le 27/09 (V58-V60 et pi_type :
## test-V58/V59/V60, test-backtransform-pi-type.R), +125 le 28/09 (test-icc-type-vocabulary.R
## 20, test-V44-sem-floor.R 15, test-V46-reliability-silent-drop.R 15,
## test-C12-agreement-sem.R 9, test-summary-se-source.R 12,
## test-reliability-heterogeneity.R 26, test-H-duplicate-advice.R 22, famille silent_drop
## du balayage de parite 6). archived 7318 -> 7340 : aucun fichier archive modifie apres
## le 24/09 11:09 ; 18 viennent des deux boucles de test-guidance.R sur la table des
## routes, qui compte six routes SEM de plus (3 assertions chacune), les 4 autres du bloc
## ".ci_triplets returns a list of triplets with val/lo/up/scale" de test-flags.R, dont
## la boucle fait 2 assertions par triplet et qui a gagne les triplets sem et sdc de la
## mesure SEM (27 -> 29 triplets ; attribution faite au lot 3, le 28/09). sims 1152 ->
## 1199 : l'etude 12 du 24/09, ses tests (33) et les controles qui parcourent les
## agregats (fraicheur, registre), trois agregats de plus.
## 2026-09-28 (soir). main 7971 -> 7991 : test-sem-bias-term-ci.R (+20), les bornes d'un
## IC de SEM rapporte decalees du terme de biais +1/(2 df) comme le point.
## 2026-09-28 (nuit, lot 3). main 7991 -> 8205 (+214) : les six fichiers test-lot3-*.R
## (labels 52, fisher-tf 32, sem 29, psychometric-helpers 34, v44-scale-metric 30,
## docs-messages 22 : 199), le balayage de parite (+13 : A5 Fisher TF, 4 ; B4 libelles
## illisibles, 9), test-V45 (+1 : "pearson" -> "observed", un expect_silent de plus) et
## test-column-type-declarations.R (+1 : le scanner voit scale_metric). archived
## inchange (7340, 1 skip) : les seules retouches y sont des etiquettes "[C9]" -> "[C13]".
## sims 1199 -> 1333 (+134), mesure fichier par fichier contre l'arbre d'avant le lot :
## test-study-13-sem-sdc.R (+38) et test-study-14-pi-coverage.R (+40), nouveaux ;
## test-study-10-reliability.R 40 -> 62 (le bloc qui constatait l'absence de 10c, 3,
## remplace par quatre blocs sur 10c, 25) ; test-aggregates-fresh.R +24 (4 assertions
## par agregat, six agregats nouveaux : 10c x 2, 13a, 13b, 13c, 14) ;
## test-runner-registry.R +8 (4 par runner, run_13 et run_14) ;
## test-audit-2026-09-12-evidence.R +2 (une par fichier d'etude, 13 et 14).
## 2026-09-29 (decisions du mainteneur et reecriture de la doc publique). main 8205 ->
## 8237 (+32) : test-lot3-sem.R +5 (V60 sur le SEM avec sem_basis vide, un bloc) ;
## test-audit-2026-09-23-fixes.R +7 (le bloc split + quantiles re-epingle : la conversion
## au n d'origine remplace le refus, 5 -> 12 assertions) ; test-pool-arms-quantiles.R +17
## (nouveau) ; test-data-extraction-default-names.R +3 (nouveau). Re-epingles sans
## changer le compte : test-lot3-docs-messages.R (B6 : "script 63" interdit dans l'aide de
## compute_sem) et test-reliability-generalization.R (les noms des fichiers de simulation
## interdits dans ?es_from_icc). archived inchange (7340, 1 skip). sims inchange (1333) :
## les retouches #' avaient perime les 41 agregats, tous regeneres et identiques a l'octet.
## 2026-10-08 (audit pre-publication des 07-08/10 et reponses du mainteneur). main 8237 ->
## 8526 (+289) : test-audit-2026-10-07-fixes.R +287 (nouveau) ; test-lot3-labels.R +1 et
## test-audit-2026-09-07-items-4-to-7.R +1 (re-epingles : un message sans code interne ; une
## borne inferieure d'IC a 0 lue comme arrondie). Douze fichiers de tests/testthat commencent
## par skip_on_cran() : check_main() pose NOT_CRAN = "true" et les execute, R CMD check sous
## les conditions de CRAN les saute. archived 7340 -> 7341 : test-endpoint-smd-variance.R +1
## (md_se NA quand les deux ET sont nuls). sims 1333 -> 1817 : la reference n'avait pas suivi
## la restructuration du 02/10 (1817 deja sur l'arbre d'avant l'audit) ; les 41 agregats
## regeneres le 08/10 sont identiques a l'octet a leur sauvegarde d'avant l'audit.
## 2026-10-08, plus tard (calibrage P1-P8 des controles, demande par le mainteneur). main
## 8526 -> 8541 (+15) : les sept blocs P1-P8 de test-audit-2026-10-07-fixes.R ;
## test-audit-2026-09-07-round2.R re-epingle sans changer le compte (le message de V47 cite
## le cote etroit de l'intervalle). archived inchange (7341, 1 skip). sims inchange (1817) :
## internal_flags.R perimait les neuf agregats des etudes 04, 05, 06, 09 et 10, regeneres
## et identiques a l'octet (le calibrage ne touche que les messages, pas les estimations).
## 2026-10-09 (SE nulles et IC de largeur nulle signales a l'entree). main 8541 -> 9127
## (+586) : test-zero-se.R (nouveau). archived 7341 -> 7343 (+2) : test-flags.R, le bloc
## "[V4] skips zero-width CI" re-epingle (2 -> 4 assertions). sims inchange (1817) une fois
## regeneres les neuf agregats des etudes 04, 05, 06, 09 et 10 que internal_flags.R perime
## (1816 + 1 echec de fraicheur d'ici la).
## 2026-10-09, plus tard (trois controles de l'audit des 47 meta-analyses : plancher de SE
## du log OR / log HR, resultats identiques entre etudes, borne d'IC saisie hors plage).
## main 9127 -> 9223 (+96) : test-flags-se-event-floor.R (38), test-flags-identical-results.R
## (25) et test-flags-user-ci-range.R (33), nouveaux. archived et sims inchanges.
## 2026-10-11 (cinq regles : effet intra-groupe saisi contre les moyennes pre/post et
## correlation implicite, dispersions pre/post de types differents, C1 et F2 pour dw/gw,
## ecart minimal pour le recouvrement des IC, precision discordante entre deux routes).
## main 9223 -> 9686 (+463) : test-flags-within-implied-r.R (236),
## test-pre-post-mixed-dispersion.R (144), test-flags-precision-routes.R (39),
## test-flags-overlap-min-diff.R (26) et test-flags-within-smd-magnitude.R (18), nouveaux ;
## aucun test existant re-epingle. Les deux premiers commencent par skip_on_cran() (53 s et
## 16 s). archived inchange (7343, 1 skip). sims inchange : toujours 1816 + 1 echec de
## fraicheur tant que les neuf agregats des etudes 04, 05, 06, 09 et 10 ne sont pas
## regeneres (internal_flags.R) ; les fonctions de R2 sont dans un fichier a part
## (internal_pre_post_dispersion.R) pour ne pas en perimer vingt de plus.
## 2026-10-12 (retouches de la seconde note du mainteneur sur ces cinq regles : avant et
## apres traites comme deux groupes independants, convention de pool generalisee,
## standardisation a deux groupes de n, annotation des routes par mediane, effectif a
## quelques unites de ses cellules 2x2, dispersions mixtes entre bras). main 9686 -> 10021
## (+335) : test-flags-within-implied-r.R reecrit (236 -> 343),
## test-pre-post-mixed-dispersion.R (144 -> 323), test-flags-precision-routes.R (39 -> 48),
## test-flags-median-conversion.R (20) et test-flags-2x2-cells-sample-size.R (20),
## nouveaux ; les 103 autres fichiers a leur compte. archived inchange (7343, 1 skip). sims
## inchange (1816 + le meme echec de fraicheur sur les neuf agregats).
## 2026-10-12, lot a part (d ou g intra-groupe rapporte par l'etude : colonnes paired_d_*,
## paired_g_*, paired_d_type et quatre routes). main 10021 -> 11205 (+1184) :
## test-paired-d-routes.R (958) et test-paired-d-pipeline.R (201, skip_on_cran()), nouveaux ;
## trois scanners voient les nouvelles colonnes et routes sans etre modifies :
## test-audit-2026-09-07-remaining-majors.R 358 -> 370 (mots de bras des feuilles),
## test-method-defaults-consistency.R 105 -> 117 (quatre routes au defaut "cooper"),
## test-column-type-declarations.R 14 -> 15 (paired_d_type) ; test-audit-2026-09-07-pool-arms.R
## re-epingle sans changer son compte (paired_d_type parmi les reglages). archived 7343 ->
## 7355 (+12) : test-guidance.R 374 -> 386 (deux boucles sur la table des routes, quatre
## routes de plus) ; test-hierarchy-sweep.R re-epingle a 78 et 11 routes (76 et 9), meme
## compte. sims 1817 -> 1825 (+8) : test-prepost-kernel-coverage.R, un bloc pour les quatre
## routes (elles passent par les routes du t apparie) et le decompte re-epingle (23 routes
## prennent pre_post_to_smd, 19 avant) ; d'ici la regeneration des neuf agregats,
## 1824 + le meme echec de fraicheur.
## 2026-10-27 (lot 5, commit 5 = tag eval-set2 : la correlation pre-post qu'une ligne
## intra-groupe donne elle-meme, par ses SD pre/post et une statistique de son changement).
## main 11205 -> 11594 (+389) : test-fixture-prepost-reviews.R (191),
## test-flags-within-row-correlation.R (88), test-flags-within-own-data.R (86) et
## test-flags-proportion-at-bound.R (8), nouveaux ; test-flags-within-implied-r.R 343 -> 356,
## test-paired-d-pipeline.R 201 -> 203, test-flags-precision-routes.R 48 -> 49 ; les 107
## autres fichiers a leur compte. archived inchange (7355, 1 skip, fichier par fichier). sims
## 1825 apres la regeneration des neuf agregats des etudes 04, 05, 06, 09 et 10 le meme jour
## (avant elle, 1824 + l'echec de fraicheur, internal_flags.R seul).
## 2026-11-02 (revue statistique et correction des bugs nets, AUDIT-2026-11-02-findings.md ;
## reecriture des pages d'aide pour CRAN dans l'autre session). main 11594 -> 11736 (+142) :
## test-audit-2026-11-02-routes.R (55), -within.R (41, skip_on_cran()) et -flags.R (49),
## nouveaux ; les re-epinglages (test-audit-2026-09-12-continuous.R, Spearman sous mathur ;
## test-flags-within-row-correlation.R ; les tests de documentation et de messages de
## l'autre session) font -3 au total. archived inchange (7355, 1 skip ;
## test-spearman-fixes.R re-epingle a compte egal). sims inchange (1825) apres la
## regeneration des 41 agregats : 39 identiques a l'octet, 02a/02b bougent sur les seules
## colonnes de SE de mathur_2sd ; le tableau "rank-disagreement" du README re-epingle
## (rho 0.64 -> 0.60, 0.09 -> 0.06).
## 2026-11-03 (audit de d2d8d14 et ses corrections) : main 13634 (+1898, les sept fichiers
## test-audit-2026-11-02b-*.R et les re-epinglages), archived 7354 (-1, un bloc re-epingle),
## sims 1826 (+1, test-app-default-target.R apres C-10) ; 41 agregats regeneres, 37 identiques.
## 2026-11-06 (questions secondaires S1, S3, S5, S9, S12, S18) : main 13823 (+54,
## test-audit-2026-11-02b-secondary.R), archived 7360 (+6, test-median-ordering.R
## re-epingle) ; sims 1826 une fois regeneres les neuf agregats qui enregistrent
## R/internal_flags.R (04, 05, 06, 09a, 09b, 10a, 10b, 10c x2), perimes d'ici la.
## 2026-11-07 (corrections de l'audit du diff d2d8d14..8b318e1, non commitees) : main 14289
## (+466, test-audit-2026-11-06-p1 a -p5 ; re-epingles test-flags-score-range.R,
## test-audit-2026-11-02b-fx3.R, -fx4a.R), archived 7360 (test-V28-V29-range-checks.R
## re-epingle, meme compte) ; sims 1826 une fois regeneres les 28 agregats perimes
## (01a a 09b, 10a a 10c, 12a a 14).
## 2026-11-07, plus tard (les cinq questions decidees par le mainteneur, non commitees) :
## main 15919 (+1630 : le balayage des tailles de groupe de test-input-guards.R, 1588, et
## test-audit-2026-11-06-decisions.R, 42), archived 7360 ; sims 1826 une fois regeneres les
## 41 agregats, tous perimes (la garde des tailles touche les fichiers de 90 routes).
## 2026-11-07, corrections de l'audit du diff 8b318e1..079b3b0 (non commitees) : main 19479
## (+3560 : test-audit-2026-11-07-f1 a -f5 et -integration, balayages des options et des tailles
## en texte compris ; re-epingles voir CLAUDE.md), archived 7360 (trois blocs V4 de test-flags.R
## re-epingles, meme compte) ; sims 1826 une fois regeneres les 41 agregats, tous perimes.
## 2026-11-09, corrections de l'audit du diff 079b3b0..0e78fae (non commitees) : main 20335
## (+856 : test-audit-2026-11-07b-f1 a -f4 et -integration, et les sept balayages permanents
## test-sweep-*.R ; re-epingles voir CLAUDE.md), archived 7361 (+1, test-V30 re-epingle) ;
## sims 1826 une fois regeneres les 41 agregats, tous perimes.
## 2026-11-13, ses quatre reponses (Q-F2-1, questions 1-3 de F3) : main 20355 (+20, le fichier
## test-audit-2026-11-07b-decisions.R ; quatre blocs re-epingles, voir CLAUDE.md), archived 7361.
## 2026-11-14, avec les lots 1-4 de reecriture des fiches : main 20360 (+5, trois blocs qui lisent
## l'aide des routes utilisateur re-epingles sur la nouvelle redaction : C-07 de fx2, nF-03 de
## p2, kA-10 de 2026-11-07b-f1), archived 7361.
## 2026-11-15, la table 2x2 derriere un OR ou un RR imprime : main 20414 (+54, le fichier
## test-or-to-rr-table-fit.R, 42, et les blocs re-epingles de quatre fichiers, voir CLAUDE.md),
## archived 7361.
## 2026-11-16, corrections de l'audit du diff 0e78fae..0222fd2 : main 21426 (+1012, les fichiers
## test-audit-2026-11-15-c1 a c7 et -integration, deux nouveaux balayages, les balayages etendus),
## archived 7361. Le soir, les six decisions du mainteneur sur les questions de la ronde :
## main 21513 (+87, le fichier test-audit-2026-11-15-decisions.R, aucun bloc re-epingle).
## 2026-11-17, corrections de l'audit large de 59f8bb0 : main 22800 (+1287, les fichiers
## test-audit-2026-11-16-k1 a k6 et -integration, trois nouveaux balayages, les balayages etendus,
## dix blocs re-epingles), archived 7362 (+1, un bloc re-epingle), sims 1826 (la sentinelle de
## l'etude 10 relevee de 12 a 13 fichiers).
## 2026-11-22, deuxieme ronde de corrections de l'audit large (constats g) : main 23466 (+666, les
## fichiers test-audit-2026-11-17-l1 a l4 et -integration, le balayage nouveau test-sweep-ci-crit, les
## balayages etendus, les blocs re-epingles), archived 7362, sims 1826.
## 2026-11-22, les reponses aux questions QH de l'audit large : main 23581 (+115, le fichier
## test-audit-2026-11-22-qh.R et douze blocs re-epingles, voir qh/repins.md), archived 7363 (+1, le
## bloc V30 re-epingle ; cinq blocs de QH9 a compte egal), sims 1826.
## 2026-11-23, troisieme ronde de corrections de l'audit large (constats f) : main 24131 (+550, les
## fichiers test-audit-2026-11-22-m1 a m4 et -integration, les balayages etendus, les blocs re-epingles
## et les cas de fH-02, voir fix3/M<n>/repins.md), archived 7366 (+3, test-pool-arms-regression.R
## re-epingle par M4), sims 1826.
## 2026-11-25, quatrieme ronde de corrections de l'audit large (constats e) : main 24498 (+367, les
## fichiers test-audit-2026-11-23-n1 a n4, les balayages etendus, les lignes eH-02/04/05/06 de m1 et m3,
## les blocs re-epingles, voir fix4/N<n>/repins.md et fix4/integration/CHANGES_main.md), archived 7366,
## sims 1826. Puis Q-N4-2 (reponse B du mainteneur, 2026-11-25) : main 24540 (+42, le bloc Q-N4-2 de
## test-audit-2026-11-23-n4.R, 44, moins les deux attentes retirees du bloc eE-02).
## 2026-11-26, cinquieme ronde de corrections de l'audit large (constats d) : main 24945 (+405, les
## fichiers test-audit-2026-11-25-p1, p2, p4 et integration, le balayage user-record etendu, les deux
## blocs re-epingles de n1, voir fix5/P<n>/repins.md et fix5/integration/CHANGES_main.md), archived 7366,
## sims 1826.
## 2026-11-27, sixieme ronde de corrections de l'audit large (constats c) : main 25413 (+468, les
## cinq fichiers nouveaux test-audit-2026-11-26-q1 .. q4 et -integration, et les balayages etendus
## user-record, user-record-guidance, mute-rows), archived 7366, sims 1825 + l'echec de fraicheur attendu.
## 2026-11-27, septieme ronde de corrections de l'audit large (constats b) : main 25993 (+580, les
## quatre fichiers nouveaux test-audit-2026-11-27-r1, r2, r4 et -integration, les balayages etendus
## mute-rows et user-record, les blocs re-epingles de q1, l4 et des deux fichiers -integration
## precedents, voir fix7/R<n>/repins.md et fix7/integration/CHANGES_main.md), archived 7366,
## sims 1825 + l'echec de fraicheur attendu.
## 2026-11-28, huitieme ronde (constats a, version reduite) : main 26138 (+145, le fichier
## test-audit-2026-11-28-fix8.R), archived 7366, sims 1825 + l'echec de fraicheur attendu.
## 2026-11-28, lot change-t (t et F des changements de deux groupes, controle etendue / IQR, cause
## d'un risque de base de 0) : main 28026 (+1888 : test-change-t-routes.R, test-change-t-pipeline.R,
## test-flags-range-iqr.R, test-baseline-risk-zero.R, et les balayages qui lisent les quatre routes
## nouvelles, dont celui des tailles, +64), archived 7378 (+12, les boucles de test-guidance.R sur
## la table des routes), sims 1843 + l'echec de fraicheur attendu (+18, le bloc du noyau poole de
## test-prepost-kernel-coverage.R). Voir audit/2026-11-24-change-t/repins.md.
## 2026-11-29, lot Mann-Whitney (z, U et p-value d'un test de Mann-Whitney, z sur les changements) :
## main 29140 (+1114 : test-mann-whitney-routes.R, test-mann-whitney-pipeline.R, les balayages qui
## lisent les quatre routes nouvelles, dont celui des tailles, et deux regles du balayage de parite),
## archived 7390 (+12, les boucles de test-guidance.R sur la table des routes), sims 1849 + l'echec de
## fraicheur attendu (+6, le noyau poole et le compte des routes de test-prepost-kernel-coverage.R).
## Voir audit/2026-11-25-mann-whitney/repins.md.
## 2026-11-30 / 12-01, travaux de la 2.0.2, lots 1 et 2 (tailles lues par les controles, controles
## apres le calcul) : main 30039 (+462 : test-v202-lot1-route-sizes.R, test-sweep-route-sizes.R,
## test-v202-lot2-after.R et les reepinglages), archived 7390, sims inchanges (non relances). Voir
## audit/2026-11-30-v202/lot1/CHANGES.md et lot2/CHANGES.md. Puis la regle de Q-R1-1 (2026-12-01) : main
## 30047 (+8, le bloc Q-R1-1 de test-v202-lot2-after.R), archived 7390 ; puis yF-03 a 2,58 a toute taille :
## main 30049 (+2, le bloc yF-03), archived 7390.
## Lot du d, du md et du U et p de Mann-Whitney des changements (2026-12-01, depart f7e30f7, non commite) :
## main 31374 (+1325 : test-change-d-routes.R, test-md-change.R, test-change-d-pipeline.R,
## test-mann-whitney-change.R, les balayages qui lisent les sept routes, les reepinglages), archived 7413 (+23, les
## boucles de test-guidance.R sur la table des routes), sims 1879 + l'echec de fraicheur (+30 : le noyau poole et le
## compte des routes de test-prepost-kernel-coverage.R). Voir audit/2026-12-01-change-d/CHANGES.md.
## Lot 3 de la 2.0.2 (2026-12-02/03, depart 3467dc4, mesure sur l'arbre propre audit/2026-11-30-v202/lot3/tree_l3) :
## main 31450 (+76 : test-v202-lot3-guidance.R, le bloc d'etat de test-sweep-mute-rows.R, les reepinglages de la
## reponse A), archived 7413, sims 1879 + l'echec de fraicheur. Voir audit/2026-11-30-v202/lot3/CHANGES.md.
## Reecriture des pages d'aide, de la vignette Psychometrics et de NEWS (2026-12-02/03, depart a6d0d89) :
## main 31440 (-10 : les reepinglages de NEWS retirent 11 expectations, les phrases longues sorties de NEWS ;
## le +1 restant vient, par difference, des reepinglages des pages d'aide), archived 7413, sims non relances.
## Voir audit/2026-12-02-doc-style-review/ (LOT*.md, checks/).
## Colonnes reverse_user_es_crude / reverse_user_es_adj (2026-12-03, depart a1d3d98) : main 31950 (+510 :
## test-v202-reverse-user.R, les balayages qui lisent les deux drapeaux, le reepinglage de G-11 de
## test-audit-2026-11-02b-fx5.R), archived 7413, sims non relances. Voir audit/2026-12-03-reverse-user/CHANGES.md.
## M1 et le test d'equivalence des routes avant-apres (2026-12-03, depart d3d62e1) : main 32214 (+264 :
## test-v202-m1.R 14 et test-prepost-route-equivalence.R 247, le reste par difference), archived 7413, sims non
## relances. Voir audit/2026-12-03-m1m2/CHANGES.md.
## M2, porte de 4 erreurs-types (2026-12-03, depart 904f8e2) : main 32230 (+16 : test-v202-m2.R), archived 7413,
## sims non relances. Voir audit/2026-12-03-m1m2/CHANGES.md, section 5.
## Lot 4 de la 2.0.2, lecture des saisies en appel direct (2026-12-04, depart b1b4e75) : main 32256 (+26 :
## test-v202-lot4-direct-inputs.R 25, et 1 ailleurs, non localisee), archived non relancee (avant tag).
## Correction du 2026-12-04 (ronde courte w) : le lot 4 donnait 32255 et non 32256 (le bloc reepingle de
## test-change-d-routes.R passe de 11 a 17 reussites, +6 et non +7 ; rien n'etait perdu). Ronde courte w (depart
## ff80ca4) : main 32325 (+70 : test-audit-2026-12-04-w.R 66, test-v202-reverse-user.R 510 -> 514), sims 1879 +
## l'echec de fraicheur (la sentinelle de l'etude 10 passe), archived non relancee (avant tag). La suite ecrit
## maintenant les reussites par bloc : audit/2026-12-04-ronde-w/suites/suite_main_blocks.csv.
## Lot 1 de la 2.0.3, fausses alertes des lignes pre/post (2026-12-08, depart d063569) : main 32442 (32435 mesure
## la nuit du 2026-12-07 avec test-v203-lot1.R a 17 blocs, plus les 7 reussites du bloc pH2 ajoute le 2026-12-08),
## archived et sims non relancees (avant tag).
## Lot 2 de la 2.0.3, lignes d'un groupe (2026-12-08, depart 4ea35c1) : main 32480 (+38 : test-v203-lot2.R 7 blocs
## et les reepinglages de V30 et d'E11), mesure en place le 2026-12-08 au soir, 0 echec, 2 sauts
## (audit/2026-12-07-fausses-alertes-prepost/suites/suite_main_blocks_lot2.csv) ; archived et sims non relancees.
## Lot 3 de la 2.0.3, signe d'une statistique de changement d'un groupe (2026-12-09, depart decb89c) : main 32536
## (+56 : test-v203-lot3.R 47, test-v203-lot1.R 60 -> 62 par le reepinglage d'eR, test-audit-2026-11-02b-fxd.R
## 554 -> 561 par les pages d'aide que le lot modifie), mesure le 2026-12-09 sur 365843c.
## Audit de la documentation du 2026-12-06 applique (2026-12-09, depart 365843c) : main 32541 (+5 : deux blocs
## reepingles qui verifient maintenant deux phrases au lieu d'une, jE-10 de test-audit-2026-11-15-c6.R 14 -> 18
## et le bloc de la vignette de test-reliability-generalization.R 3 -> 4), 0 echec, 2 sauts, bloc par bloc dans
## audit/2026-12-08-v203-cran/doc/suites/ ; archived et sims non relancees (avant tag).
## Preparation de 2.0.3 pour CRAN, phase 1 (2026-12-09, depart 47642e3) : main 33027 (+486 : test-v203-prep.R 441,
## test-cran-subset.R 30, test-compare-df.R 13, test-see-input-data.R +2 car "rd" entre dans ses deux boucles ;
## reepingles : "rd" quitte la liste des mesures refusees de test-see-input-data.R, ".caller" et ".info" quittent
## not_numeric4 de test-v202-lot4-direct-inputs.R), 0 echec, 2 sauts, bloc par bloc dans
## audit/2026-12-08-v203-cran/prep/suites/ ; archived et sims non relancees (avant tag). Le 2026-12-10 : 33037 (+10, le
## bloc du message de compare_df() pour un chemin complet dans test-v203-prep.R ; fichier relance seul, suite non relancee).
## Lot de la calibration de 2.0.3 (A, D, M ; 2026-12-12, depart 746789e) : main 33722 (+191 : test-v203-calibration.R
## 184, test-audit-2026-11-02b-fxd.R 564 -> 571 parce que H-06 lit les sept blocs roxygen @noRd du nouveau
## R/internal_flags_pools.R), 0 echec ; mesure sur une copie propre (33713 le 2026-12-13 apres la reponse a Q1, 5 blocs sautes dont les 3 de test-buildignore.R, ses 9 reussites dans le depot),
## bloc par bloc dans audit/2026-12-08-v203-cran/lot_cal/suites/suite_main_blocks.csv ; archived et sims non relancees.
## Correction de qA-01 (2026-12-14, depart 4ed9e64) : main 33777 (+55 : le bloc du signe du pool dans
## test-v203-calibration.R), 0 echec ; mesure sur une copie propre plus profonde d'un dossier (lot_cal/qa01/copy_main) : 33668,
## ou H-06 de test-audit-2026-11-02b-fxd.R ne trouve pas web/input.html (326 au lieu de 426) et test-buildignore.R saute
## ses 9 ; ces deux fichiers relances dans le depot donnent 426 et 9 (lot_cal/qa01/suites/) ; archived et sims non relancees.
BASELINE <- c(main = 33777L, archived = 7413L, sims = 1880L)


.report <- function(label, r, key = NULL) {
  d <- as.data.frame(r)
  n <- c(pass = sum(d$passed), fail = sum(d$failed),
         err = sum(d$error), skip = sum(d$skipped))
  msg <- sprintf("%-9s PASS %d  FAIL %d  ERROR %d  SKIP %d",
                 label, n[["pass"]], n[["fail"]], n[["err"]], n[["skip"]])
  if (!is.null(key) && key %in% names(BASELINE))
    msg <- paste0(msg, sprintf("   (reference %d, ecart %+d)",
                               BASELINE[[key]], n[["pass"]] - BASELINE[[key]]))
  message(msg)
  ## REGARDE LA COLONNE error, PAS SEULEMENT failed : un bloc test_that qui ERREUR
  ## rapporte failed = 0 tout en abandonnant chaque assertion qui suit.
  bad <- d[d$failed > 0 | d$error > 0, c("file", "test"), drop = FALSE]
  if (nrow(bad)) {
    message("  -- blocs en echec --")
    print(bad, row.names = FALSE)
    stop(sprintf("%s failed: %d failed expectations and %d test errors.",
                 label, n[["fail"]], n[["err"]]), call. = FALSE)
  }
  invisible(n)
}


## ---------------------------------------------------------------- les trois suites

#' Suite principale : tests/testthat/  (~4 min)
check_main <- function() {
  withr::with_dir(PKG_ROOT, withr::with_envvar(c(NOT_CRAN = "true"),
    .report("MAIN", devtools::test(reporter = "silent"), "main")))
}


#' Suite archivee : tests_save/checked/  (~25 min)
#'
#' TROIS PARTICULARITES, et chacune la casse si on l'oublie :
#'   * devtools::test() NE LA LANCE PAS -- elle est hors de tests/testthat/, donc
#'     invisible pour lui. C'est une suite a part entiere, et c'est elle qui a
#'     rattrape une regression de 19 assertions que la principale laissait passer.
#'   * pkgload::load_all() est obligatoire : ces tests appellent des fonctions
#'     INTERNES (.d_j, les kernels pre/post...).
#'   * package = "metaConvert" sinon les helpers ne se resolvent pas.
#'
#' @param files un ou plusieurs noms de fichiers pour n'en lancer qu'une partie
#' @param verbose TRUE pour voir quels tests echouent plutot que le seul total
.archived_test_files <- function(path = file.path(PKG_ROOT, "tests_save", "checked")) {
  sort(list.files(path, pattern = "^test[-_].*\\.[rR]$", recursive = TRUE,
                  full.names = TRUE))
}

check_archived <- function(files = NULL, verbose = FALSE) {
  withr::with_dir(PKG_ROOT, withr::with_envvar(c(NOT_CRAN = "true"), {
    pkgload::load_all(PKG_ROOT, quiet = TRUE)
    rep <- if (verbose) "summary" else "silent"
    all_files <- is.null(files)
    if (all_files) files <- .archived_test_files()
    if (!length(files)) stop("No archived test files found.", call. = FALSE)
    res <- lapply(files, function(f) {
        p <- if (file.exists(f)) f else file.path("tests_save/checked", f)
        as.data.frame(testthat::test_file(p, reporter = rep, package = "metaConvert",
                                          stop_on_failure = FALSE))
      })
    .report("ARCHIVED", do.call(rbind, res), if (all_files) "archived" else NULL)
  }))
}


#' Suite simulations : une TROISIEME suite que ni l'une ni l'autre n'execute (~1 min)
check_sims <- function() {
  ## run_tests.R deduit sa racine du repertoire courant, d'ou le with_dir
  executable <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
  status <- withr::with_dir(file.path(PKG_ROOT, "simulations"),
    system2(file.path(R.home("bin"), executable), "tests/run_tests.R"))
  if (!identical(as.integer(status), 0L)) {
    stop(sprintf("Simulation tests failed with exit status %s.", status), call. = FALSE)
  }
  invisible(status)
}


#' Les trois suites, du moins cher au plus cher (pour echouer tot)
check_all <- function() { check_sims(); check_main(); check_archived(); invisible(NULL) }


## ---------------------------------------------------------------- R CMD check

#' R CMD check --as-cran
check_cran <- function(build_vignettes = TRUE) {
  tar <- pkgbuild::build(PKG_ROOT, dest_path = tempdir(), vignettes = build_vignettes)
  rcmdcheck::rcmdcheck(tar, args = "--as-cran", error_on = "warning")
}


#' La flavour noSuggests, reproduite localement et SANS RIEN DESINSTALLER
#'
#' _R_CHECK_DEPENDS_ONLY_ restreint le check aux Depends/Imports/LinkingTo. Ce n'est
#' pas optionnel ici : la route tetrachorique a besoin de mvtnorm, un *Suggests*, et
#' sans lui elle renvoie NA avec une simple notice -- donc un test qui affirme une
#' valeur tetrachorique echoue EN SILENCE, et R CMD check ERREUR sur la flavour
#' noSuggests de CRAN. CLAUDE.md note que ca a regresse DEUX fois.
check_nosuggests <- function() {
  # vignettes = TRUE: a tarball built without them has no inst/doc, and R CMD check
  # then WARNs "Package vignettes without corresponding single PDF/HTML" -- two
  # warnings that error_on = "warning" turned into a failed release check on
  # 2026-09-19, on a tree whose --as-cran check was 0/0/0. The 2026-09-12 release
  # record checked both flavours on ONE vignette-built tarball; do the same.
  tar <- pkgbuild::build(PKG_ROOT, dest_path = tempdir(), vignettes = TRUE)
  rcmdcheck::rcmdcheck(tar, args = "--no-manual",
                       libpath = .libPaths(),
                       env = c(`_R_CHECK_DEPENDS_ONLY_` = "true"),
                       error_on = "warning")
}


## ---------------------------------------------------------------- plateformes CRAN

#' win-builder : R-devel / release / oldrelease sur Windows
#'
#' CE SONT DES ENVOIS VERS UN SERVICE EXTERNE. La tarball part sur
#' win-builder.r-project.org et le resultat arrive PAR MAIL a l'adresse Maintainer de
#' DESCRIPTION, sous ~30 min. Rien ne s'affiche dans la console : si le mail n'arrive
#' pas, regarde les indesirables.
#'
#' R-devel est celui qui compte pour CRAN -- c'est la version contre laquelle ils
#' testeront. release/oldrelease verifient que tu ne casses pas les utilisateurs qui
#' n'ont pas mis a jour.
#'
#' @param which "devel" (defaut), "release", "oldrelease" ou "all"
check_win <- function(which = c("devel", "release", "oldrelease", "all")) {
  which <- match.arg(which)
  if (which %in% c("devel", "all"))      devtools::check_win_devel(PKG_ROOT)
  if (which %in% c("release", "all"))    devtools::check_win_release(PKG_ROOT)
  if (which %in% c("oldrelease", "all")) devtools::check_win_oldrelease(PKG_ROOT)
  message("Envoye. Resultat par mail sous ~30 min a l'adresse Maintainer de DESCRIPTION.")
}


#' macOS builder -- l'autre plateforme que CRAN teste (envoi externe lui aussi)
check_mac <- function() devtools::check_mac_release(PKG_ROOT)


## ---------------------------------------------------------------- dependances

#' Hygiene des dependances : declare vs reellement utilise
#'
#' R CMD check attrape "utilise mais non declare". Il n'attrape PAS l'inverse : un
#' Imports declare que plus rien n'appelle reste invisible, et c'est une installation
#' imposee aux utilisateurs pour rien. Il ne dit pas non plus si un Suggests manque
#' SUR CETTE MACHINE -- or un Suggests absent fait sauter des tests en silence.
check_deps <- function() {
  ## D'ABORD : QUELLE R, QUELLE BIBLIOTHEQUE ?
  ##
  ## Un Suggests "manquant" est presque toujours un probleme de bibliotheque, pas
  ## d'installation. Cas vu le 2026-08-26 : Rscript (R 4.5.1) voyait les 16 Suggests,
  ## la session RStudio n'en voyait que 10 -- les six autres etaient installes dans
  ## win-library/4.5 tandis que la session tournait sous une autre R, donc sur
  ## win-library/4.6. Rien n'echoue dans ce cas : des tests SAUTENT, le total
  ## d'assertions baisse, et la suite reste verte. D'ou l'affichage systematique.
  cat(R.version.string, "\n")
  cat("Bibliotheques (.libPaths) :\n"); for (p in .libPaths()) cat("  ", p, "\n")
  cat("\n")

  d <- read.dcf(file.path(PKG_ROOT, "DESCRIPTION"))
  field <- function(f) {
    if (!f %in% colnames(d)) return(character(0))
    x <- strsplit(gsub("[[:space:]]+", "", d[1, f]), ",")[[1]]
    setdiff(sub("[(].*", "", x), c("R", ""))
  }
  imports  <- field("Imports")
  suggests <- field("Suggests")

  ## ce que le code appelle explicitement, sous la forme pkg::fun
  src <- unlist(lapply(list.files(file.path(PKG_ROOT, "R"), pattern = "[.]R$",
                                  full.names = TRUE), readLines, warn = FALSE))
  src <- src[!grepl("^[[:space:]]*#", src)]
  used <- unique(sub("::.*", "", unlist(regmatches(
    src, gregexpr("[A-Za-z][A-Za-z0-9._]*::", src)))))
  ## ... plus ce que NAMESPACE importe en bloc
  ns <- readLines(file.path(PKG_ROOT, "NAMESPACE"), warn = FALSE)
  imp <- grep("^import", ns, value = TRUE)
  used <- unique(c(used, sub("^import[a-zA-Z]*\\(([^,)]+).*", "\\1", imp)))

  unused <- setdiff(imports, used)
  miss   <- suggests[!vapply(suggests, requireNamespace, logical(1), quietly = TRUE)]

  cat("Imports declares  :", paste(imports, collapse = ", "), "\n")
  cat("  jamais vus en pkg::fun ni en import() :",
      if (length(unused)) paste(unused, collapse = ", ") else "aucun", "\n")
  cat("  (verifie a la main avant d'en retirer un : il peut etre utilise via une\n")
  cat("   methode S3 ou un appel dynamique que ce grep ne voit pas)\n\n")
  cat("Suggests declares :", length(suggests), "\n")
  cat("  NON installes sur cette machine :",
      if (length(miss)) paste(miss, collapse = ", ") else "aucun", "\n")
  if (length(miss)) {
    cat("  -> des tests vont SAUTER EN SILENCE. Le total d'assertions baisse et la\n")
    cat("     suite reste verte : c'est le pire des deux mondes. Installe d'abord :\n")
    cat(sprintf('     install.packages(c(%s))\n',
                paste(sprintf('"%s"', miss), collapse = ", ")))
    cat("     Si ces paquets existent deja pour une AUTRE version de R, c'est une\n")
    cat("     question de bibliotheque, pas d'installation -- compare .libPaths()\n")
    cat("     ci-dessus avec win-library/<version>.\n")
  }
  invisible(list(unused_imports = unused, missing_suggests = miss))
}


#' Dependances inverses (metaumbrella appelle les es_from_* en direct)
#'
#' A LANCER DEPUIS UNE SESSION R QUI N'A PAS CHARGE metaConvert : pkgload::load_all()
#' compte comme un chargement et fait echouer l'installation. Redemarre R d'abord.
check_revdeps <- function(tarball = NULL) {
  if ("metaConvert" %in% loadedNamespaces())
    stop("metaConvert est charge dans cette session -- redemarre R avant de lancer ceci")
  withr::with_dir(PKG_ROOT, {
    source("revdep/check-revdeps.R")
    get("check_revdeps", envir = globalenv())(tarball)
  })
}


## ---------------------------------------------------------------- la sequence

#' Tout ce qui se fait en local avant une soumission CRAN, du moins cher au plus cher
.assert_package_check <- function(result, label) {
  if (length(result$errors) || length(result$warnings)) {
    stop(sprintf("%s failed: %d errors and %d warnings.", label,
                 length(result$errors), length(result$warnings)), call. = FALSE)
  }
  invisible(result)
}

check_before_cran <- function() {
  check_deps()
  check_sims(); check_main(); check_archived()
  cran <- check_cran()
  print(cran)
  .assert_package_check(cran, "CRAN check")
  nosuggests <- check_nosuggests()
  print(nosuggests)
  .assert_package_check(nosuggests, "noSuggests check")
  message("\nRestent, et chacun depuis un etat propre :")
  message("  check_win('devel')   # envoi externe, reponse par mail sous ~30 min")
  message("  check_revdeps()      # REDEMARRE R d'abord")
}
