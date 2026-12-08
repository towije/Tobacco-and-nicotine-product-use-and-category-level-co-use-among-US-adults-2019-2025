# NHIS 2019-2025: prevalence of e-cigarette use among adults (18+).
# Run from the project directory: Rscript 020-prv-nhis.r
# Optionally: Rscript 020-prv-nhis.r /path/to/NHIS /output/directory
# Packages (one-time installation): install.packages(c("data.table", "survey"))
# Definitions: NHIS Adult.sps (SPSS syntax, VALUE LABELS).
# Crude estimates (not age-standardised), each year separately.
# CI: Taylor linearisation for the sample design, logit transformation, 95%.

for (package in c("data.table", "survey")) {
    if (!requireNamespace(package, quietly = TRUE)) {
        stop("Package missing: ", package, ". Run install.packages('", package, "').")
    }
}
library(data.table)

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1L) args[1L] else "../../data/GSTHRDB Update/NHIS"
output_dir <- if (length(args) >= 2L) args[2L] else "data"
archive_dir <- "../../data/NHIS"
years <- 2019:2025

# Prefer a CSV in the input directory, then the year subdirectory, then ZIP
# archives. Empty files are not treated as available data.
find_input <- function(year) {
    short <- substr(as.character(year), 3L, 4L)
    candidates <- c(
        file.path(input_dir, paste0("adult", short, ".csv")),
        file.path(input_dir, year, paste0("adult", short, ".csv")),
        file.path(input_dir, paste0("adult", short, "csv.zip")),
        file.path(input_dir, year, paste0("adult", short, "csv.zip")),
        file.path(archive_dir, year, paste0("adult", short, "csv.zip"))
    )
    available <- candidates[file.exists(candidates) & !is.na(file.size(candidates)) &
                                file.size(candidates) > 0]
    if (length(available)) available[1L] else NA_character_
}

read_input <- function(path) {
    if (!grepl("\\.zip$", path, ignore.case = TRUE)) return(fread(path))
    members <- unzip(path, list = TRUE)$Name
    member <- members[grepl("(^|/)adult[0-9]{2}\\.csv$", members, ignore.case = TRUE)]
    if (length(member) != 1L) stop("Cannot unambiguously select a CSV file from ", path)
    tmp <- tempfile("nhis-")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE))
    extracted <- unzip(path, files = member, exdir = tmp, junkpaths = TRUE)
    fread(extracted)
}

prepare_data <- function(d, year) {
    required <- c("SRVY_YR", "WTFA_A", "PSTRAT", "PPSU", "SEX_A",
                  "ECIGEV_A", "ECIGNOW_A", "SMKECIGST_A")
    missing <- setdiff(required, names(d))
    if (length(missing)) stop(year, ": missing variables: ", paste(missing, collapse = ", "))
    if (anyNA(d$SRVY_YR) || any(d$SRVY_YR != year)) stop("Survey year mismatch: ", year)
    if (anyNA(d[, .(WTFA_A, PSTRAT, PPSU)]) ||
        any(!is.finite(d$WTFA_A) | d$WTFA_A <= 0)) stop(year, ": invalid design/weights")
    allowed <- list(SEX_A = c(1, 2, 7, 8, 9), ECIGEV_A = c(1, 2, 7, 8, 9),
                    ECIGNOW_A = c(1, 2, 3, 7, 8, 9), SMKECIGST_A = c(1:4, 9))
    for (v in names(allowed)) {
        if (any(!is.na(d[[v]]) & !d[[v]] %in% allowed[[v]])) {
            stop(year, ": unexpected code in ", v, "; check the SPSS syntax")
        }
    }
    # SMKECIGST_A: 1 current, 2 former, 3 never, 4/9 status unknown.
    # ECIGNOW_A: 1 every day, 2 some days, 3 not at all; 7/8/9 missing.
    # Never-users have a structural NA in ECIGNOW_A but are coded 0.
    d[, current_use := fifelse(SMKECIGST_A %in% 1:3,
                              as.numeric(SMKECIGST_A == 1), NA_real_)]
    d[, daily_use := fcase(
        SMKECIGST_A %in% c(2, 3), 0,
        SMKECIGST_A == 1 & ECIGNOW_A == 1, 1,
        SMKECIGST_A == 1 & ECIGNOW_A == 2, 0,
        default = NA_real_
    )]
    # Independent check of the recode against the ever/now questions.
    expected <- rep(NA_real_, nrow(d))
    expected[d$ECIGEV_A %in% 2] <- 0
    eligible <- d$ECIGEV_A %in% 1 & d$ECIGNOW_A %in% 1:3
    expected[eligible] <- as.numeric(d$ECIGNOW_A[eligible] %in% c(1, 2))
    if (!isTRUE(all.equal(d$current_use, expected, check.attributes = FALSE))) {
        stop(year, ": SMKECIGST_A niezgodne z ECIGEV_A/ECIGNOW_A")
    }
    if (any(d$daily_use > d$current_use, na.rm = TRUE) ||
        any(is.na(d$daily_use) != is.na(d$current_use))) stop(year, ": inconsistent indicators")
    d
}

estimate_year <- function(d, year, path) {
    # The full design is built BEFORE subsetting sex domains and valid responses.
    design <- survey::svydesign(ids = ~PPSU, strata = ~PSTRAT,
                                weights = ~WTFA_A, nest = TRUE, data = d)
    groups <- list(total = rep(TRUE, nrow(d)), male = d$SEX_A %in% 1,
                   female = d$SEX_A %in% 2)
    rbindlist(lapply(names(groups), function(sex) {
        in_group <- groups[[sex]]
        rbindlist(lapply(c("current_use", "daily_use"), function(indicator) {
            valid <- in_group & !is.na(d[[indicator]])
            x <- d[[indicator]][valid]
            w <- d$WTFA_A[valid]
            if (!length(x) || length(unique(x)) < 2L) {
                stop(year, "/", sex, "/", indicator, ": no data or constant indicator")
            }
            domain <- design[valid, ]
            fit <- survey::svyciprop(reformulate(indicator), domain,
                                     method = "logit", level = 0.95)
            ci <- as.numeric(confint(fit))
            # Check the point estimate independently of the survey package.
            stopifnot(abs(as.numeric(coef(fit)) - weighted.mean(x, w)) < 1e-8)
            data.table(
                year = year, sex = sex, indicator = indicator,
                prevalence_pct = 100 * as.numeric(coef(fit)),
                se_pct = 100 * as.numeric(survey::SE(fit)),
                ci95_lower_pct = 100 * ci[1L], ci95_upper_pct = 100 * ci[2L],
                n_group = sum(in_group), n_valid = sum(valid),
                n_missing = sum(in_group & is.na(d[[indicator]])),
                n_users = sum(x), weighted_denominator = sum(w),
                weighted_users = sum(w * x),
                n_unknown_sex_all = sum(!d$SEX_A %in% c(1, 2)),
                source_file = path
            )
        }))
    }))
}

run_nhis <- function() {
    old_options <- options(survey.lonely.psu = "fail", survey.adjust.domain.lonely = FALSE)
    on.exit(options(old_options))
    results <- list()
    manifest <- list()
    for (year in years) {
        path <- find_input(year)
        if (is.na(path)) {
            warning(year, ": no non-empty data file; year skipped", call. = FALSE)
            manifest[[as.character(year)]] <- data.table(year = year, status = "missing",
                                                        source_file = NA_character_)
            next
        }
        message("NHIS ", year, ": ", path)
        d <- prepare_data(read_input(path), year)
        results[[as.character(year)]] <- estimate_year(d, year, path)
        quarter_var <- intersect(c("INTV_QRT", "INTV_QRT2"), names(d))
        quarters <- if (length(quarter_var)) {
            paste(sort(unique(d[[quarter_var[1L]]])), collapse = ",")
        } else NA_character_
        manifest[[as.character(year)]] <- data.table(
            year = year, status = "ok", source_file = path,
            n_records = nrow(d), quarter_codes = quarters,
            note = if (year == 2025) {
                "Adult.sps: INTV_QRT2=9 means Modified Quarter 4; INTV_MON2=99 November-December"
            } else ""
        )
    }
    if (!length(results)) stop("No data found in ", input_dir)
    result <- rbindlist(results)
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    fwrite(result, file.path(output_dir, "nhis-ecig-prevalence-2019-2025.csv"), na = "NA")
    fwrite(rbindlist(manifest, fill = TRUE),
           file.path(output_dir, "nhis-input-status-2019-2025.csv"), na = "NA")
    print(result[, .(year, sex, indicator, prevalence_pct, ci95_lower_pct, ci95_upper_pct)])
    message("Saved results and data availability report to: ", output_dir)
    invisible(result)
}

nhis_prevalence <- run_nhis()
