# Read-only audit of historical input; run from the NHIS project directory.
# Outputs are separate from the established 2019-2025 analysis.
library(data.table)
source("030-product-prevalence.r")
source("040-polyuse-prevalence.r")
input <- new.env()
load("data/nhis0418.RData", input)
out <- "results/historical-audit"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
options(survey.lonely.psu = "fail", survey.adjust.domain.lonely = FALSE)
inventory <- estimates <- completeness <- labels <- list()
for (year in 2004:2018) {
    d <- as.data.frame(input[[sprintf("d%02d", year %% 100)]])
    names(d) <- toupper(names(d))
    stopifnot(all(d$SRVY_YR == year), all(is.finite(d$WTFA_SA)), all(d$WTFA_SA > 0))
    relevant <- grep("SMK|CIG|PIPE|TOB|WTFA|STRAT|PSU|^SEX$|^AGE", names(d), value = TRUE)
    for (v in relevant) labels[[length(labels) + 1L]] <- data.table(
        year, variable = v, label = paste(attr(d[[v]], "label"), collapse = ";"),
        n_valid_raw = sum(!is.na(d[[v]])),
        codes = paste(sort(unique(as.numeric(d[[v]]))), collapse = ";"))
    d[] <- lapply(d, function(x) if (is.numeric(x)) as.numeric(x) else x)
    strata <- intersect(c("STRATUM", "STRAT_P", "PSTRAT"), names(d))
    psu <- intersect(c("PSU", "PSU_P", "PPSU"), names(d))
    inventory[[length(inventory) + 1L]] <- data.table(
        year, n = nrow(d), n_variables = ncol(d), weight = "WTFA_SA",
        strata = paste(strata, collapse = ";"), psu = paste(psu, collapse = ";"),
        sex = "SEX" %in% names(d), age = "AGE_P" %in% names(d),
        cigarettes = "SMKSTAT2" %in% names(d),
        ecigarettes = any(c("ECIGEV", "ECIGEV2") %in% names(d)),
        other_smoked_combined = "OTHCIGEV" %in% names(d),
        cigars_separate = "CIGAREV2" %in% names(d),
        pipes_separate = "PIPEV2" %in% names(d),
        smokeless = any(c("SMKLESEV", "SMKLSTB1") %in% names(d)))
    d$WTFA_A <- d$WTFA_SA
    check_codes(d$SMKSTAT2, c(1:5, 9), "SMKSTAT2")
    known <- d$SMKSTAT2 %in% 1:4
    d$cigarettes_daily <- ifelse(known, as.numeric(d$SMKSTAT2 == 1), NA_real_)
    d$cigarettes_current <- ifelse(known, as.numeric(d$SMKSTAT2 %in% 1:2), NA_real_)
    products <- "cigarettes"
    mapping <- list()
    if (year == 2014) mapping$ecigarettes <- c("ECIGEV", "ECIGED")
    if (year >= 2016) mapping <- list(ecigarettes = c("ECIGEV2", "ECIGCUR2"),
        cigars = c("CIGAREV2", "CIGCUR2"), pipes_hookah = c("PIPEV2", "PIPECUR2"),
        smokeless = c("SMKLSTB1", "SMKLSCR2"))
    for (p in names(mapping)) {
        v <- mapping[[p]]
        x <- recode_product(d[[v[1]]], d[[v[2]]], p)
        for (i in names(x)) d[[paste(p, i, sep = "_")]] <- x[[i]]
        products <- c(products, p)
    }
    if (!length(strata) || !length(psu)) next
    d$PSTRAT <- d[[strata]]; d$PPSU <- d[[psu]]
    stopifnot(!anyNA(d[c("PSTRAT", "PPSU")]))
    check_codes(d$SEX, c(1, 2, 7:9), "SEX")
    check_codes(d$AGE_P, c(18:85, 97:99), "AGE_P")
    d$sex <- factor(ifelse(d$SEX %in% 1:2, d$SEX, NA), levels = 1:2,
                    labels = c("male", "female"))
    d$age_group <- cut(ifelse(d$AGE_P %in% 18:85, d$AGE_P, NA),
        c(18, 25, 45, 65, Inf), right = FALSE, labels = c("18-24", "25-44", "45-64", "65+"))
    if (year >= 2016) {
        d <- prepare_polyuse(d, year)
        completeness[[length(completeness) + 1L]] <- data.table(year,
            n_complete = sum(d$polyuse_complete), n_missing = sum(!d$polyuse_complete),
            weighted_complete_pct = 100 * weighted.mean(d$polyuse_complete, d$WTFA_A))
        products <- c(products, "poly_use", "triple_use")
    }
    design <- survey::svydesign(ids = ~PPSU, strata = ~PSTRAT, weights = ~WTFA_A,
                               nest = TRUE, data = d)
    for (g in make_domains(d)) for (p in products) for (i in c("daily", "current"))
        estimates[[length(estimates) + 1L]] <- estimate_cell(design, d, g, p, i, year)
}
fwrite(rbindlist(inventory), file.path(out, "availability.csv"))
fwrite(rbindlist(labels), file.path(out, "variable-audit.csv"))
res <- rbindlist(estimates)
fwrite(res, file.path(out, "feasibility-estimates.csv"))
fwrite(rbindlist(completeness), file.path(out, "polyuse-completeness.csv"))
print(res[grouping == "total", .(year, product, indicator, prevalence_pct, status)])
print(res[, .N, by = status])
print(rbindlist(completeness))
